"""An override of a template parameter must reach the steps.

A serialized template step carries its inherited parameters as
placeholders (``"mult": "{mult}"``). ``extend_template`` put an override
only into the spec ``defaults``, which a step value beats, so the build
filled the parameter from the caller or the template default instead:
``overrides={"mult": 3}`` gave a singlet on every step, and
``overrides={"method": "PBE0"}`` kept B3LYP. The same path serves
``workflow_builder.build_workflow(base_template=..., edits=...)``.
"""
from __future__ import annotations

import pytest

from delfin.tools import user_workflows as uw
from delfin.tools.pipeline import PipelineTemplate

_DFT = ("orca_opt", "orca_freq")
_SPIN = ("xtb_opt",) + _DFT
# What an application passes when its caller gives nothing (its ParamSpec
# defaults): the override must win over these.
_CALLER = dict(smiles="CCO", charge=0, method="B3LYP", basis="def2-SVP")

_CASES = [
    ({"mult": 3}, _SPIN, "mult", 3),
    ({"method": "PBE0"}, _DFT, "method", "PBE0"),
    ({"basis": "def2-TZVP"}, _DFT, "basis", "def2-TZVP"),
]


def _values(spec, steps, key):
    pipe = PipelineTemplate.from_dict(spec).build(**_CALLER)
    return {s.label: s.kwargs.get(key) for s in pipe._trunk
            if s.step_name in steps}


@pytest.mark.parametrize("overrides,steps,key,want", _CASES,
                         ids=lambda c: next(iter(c)) if isinstance(c, dict) else None)
def test_extend_template_applies_the_override(overrides, steps, key, want):
    spec = uw.extend_template("classic_opt_freq", overrides=overrides)
    got = _values(spec, steps, key)
    assert got and set(got.values()) == {want}, got


@pytest.mark.parametrize("overrides,steps,key,want", _CASES,
                         ids=lambda c: next(iter(c)) if isinstance(c, dict) else None)
def test_build_workflow_applies_the_override(overrides, steps, key, want):
    from delfin.agent import workflow_builder as wb

    result = wb.build_workflow("optimise and compute frequencies",
                               base_template="classic_opt_freq",
                               edits={"overrides": overrides}, geometry=False)
    got = _values(result["spec"], steps, key)
    assert got and set(got.values()) == {want}, got


def test_an_override_leaves_concrete_and_other_values_alone():
    """The xTB step's explicit XTB2 stays; a redox override of the neutral
    multiplicity leaves the oxidised and reduced species on their own."""
    spec = uw.extend_template("classic_opt_freq", overrides={"method": "PBE0"})
    xtb = [s for s in spec["steps"] if s["step"] == "xtb_opt"]
    assert xtb and all(s["kwargs"]["method"] == "XTB2" for s in xtb)

    spec = uw.extend_template("redox_potential", overrides={"mult": 5})
    pipe = PipelineTemplate.from_dict(spec).build(**_CALLER, mult_ox=4,
                                                  mult_red=6)
    trunk = {s.kwargs["mult"] for s in pipe._trunk if s.step_name in _SPIN}
    branches = {b: {s.kwargs["mult"] for s in bp._trunk}
                for b, bp in pipe._branches.items()}
    assert trunk == {5}
    assert branches == {"oxidation": {4}, "reduction": {6}}


def test_without_an_override_the_caller_still_decides():
    spec = uw.extend_template("classic_opt_freq")
    pipe = PipelineTemplate.from_dict(spec).build(**_CALLER, mult=3)
    assert {s.kwargs["mult"] for s in pipe._trunk if s.step_name in _SPIN} == {3}
    pipe = PipelineTemplate.from_dict(spec).build(**_CALLER)
    assert {s.kwargs["mult"] for s in pipe._trunk if s.step_name in _SPIN} == {1}


def test_the_source_template_is_not_changed():
    from delfin.tools.templates import classic_opt_freq

    before = classic_opt_freq.to_dict()
    uw.extend_template("classic_opt_freq", overrides={"mult": 3, "method": "PBE0"})
    assert classic_opt_freq.to_dict() == before
