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

import copy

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


# --- the binding itself, one path each ---------------------------------


def test_an_override_reaches_the_branches_through_their_arithmetic():
    """redox_potential: the branches hold "{charge}+1"/"{charge}-1"; an
    override charge=2 must give 3 and 1 there and 2 on the trunk."""
    spec = uw.extend_template("redox_potential", overrides={"charge": 2})
    assert {s["kwargs"]["charge"] for s in spec["branches"]["oxidation"]} == {3}
    assert {s["kwargs"]["charge"] for s in spec["branches"]["reduction"]} == {1}
    pipe = PipelineTemplate.from_dict(spec).build(**_CALLER, mult_ox=2,
                                                  mult_red=2)
    assert {s.kwargs["charge"] for s in pipe._trunk if s.step_name in _SPIN} == {2}
    got = {b: {s.kwargs["charge"] for s in bp._trunk}
           for b, bp in pipe._branches.items()}
    assert got == {"oxidation": {3}, "reduction": {1}}


def test_an_added_step_gets_the_override():
    spec = uw.extend_template(
        "classic_opt_freq", overrides={"method": "PBE0"},
        add=[{"step": "orca_sp", "label": "sp",
              "kwargs": {"method": "{method}"}}])
    assert spec["steps"][-1]["kwargs"]["method"] == "PBE0"


def _template(*steps, defaults=None):
    return {"name": "t", "template": True, "defaults": defaults or {},
            "steps": list(steps)}


def test_a_legacy_flat_step_gets_the_override():
    """An old spec writes kwargs as siblings of "step"."""
    spec = uw._apply_edits(_template(
        {"step": "orca_opt", "label": "o", "mult": "{mult}", "method": "B3LYP"}),
        overrides={"mult": 3})
    step = spec["steps"][0]
    assert step["mult"] == 3 and step["method"] == "B3LYP"
    assert step["step"] == "orca_opt" and step["label"] == "o"
    built = PipelineTemplate.from_dict(spec).build()
    assert built._trunk[0].kwargs["mult"] == 3


def test_placeholders_inside_dicts_lists_and_strings_are_bound():
    spec = uw._apply_edits(_template(
        {"step": "orca_opt", "label": "o", "kwargs": {
            "solvation": {"model": "CPCM({solvent})", "eps": 1.0},
            "keywords": ["{solvent}", "TightSCF", "{method}"],
            "solvent": "{solvent}"}}),
        overrides={"solvent": "water"})
    kw = spec["steps"][0]["kwargs"]
    assert kw["solvation"] == {"model": "CPCM(water)", "eps": 1.0}
    assert kw["keywords"] == ["water", "TightSCF", "{method}"]
    assert kw["solvent"] == "water"


def test_an_override_of_the_wrong_type_is_named_not_raised_raw():
    with pytest.raises(ValueError, match=r"'\{mult\}\+1'.*'o'") as err:
        uw._apply_edits(_template(
            {"step": "orca_opt", "label": "o", "kwargs": {"mult": "{mult}+1"}}),
            overrides={"mult": "3"})
    assert isinstance(err.value.__cause__, TypeError)


def test_a_step_that_inherits_only_from_the_defaults_gets_the_override():
    spec = uw._apply_edits(_template(
        {"step": "orca_opt", "label": "o", "kwargs": {}},
        defaults={"mult": "{mult}", "method": "{method}"}),
        overrides={"mult": 3})
    assert spec["defaults"]["mult"] == 3
    built = PipelineTemplate.from_dict(spec).build(mult=1, method="B3LYP")
    assert built._trunk[0].kwargs == {"mult": 3, "method": "B3LYP"}


def test_only_step_arguments_are_bound_and_the_input_stays():
    """A label names the step for later remove/replace edits, so it is
    never rewritten; the spec handed in is not changed in place."""
    src = _template(
        {"step": "orca_opt", "label": "opt_{method}", "method": "{method}"},
        {"step": "orca_freq", "label": "f", "kwargs": {"method": "{method}"}})
    before = copy.deepcopy(src)
    spec = uw._apply_edits(src, overrides={"method": "PBE0"})
    assert spec["steps"][0] == {"step": "orca_opt", "label": "opt_{method}",
                                "method": "PBE0"}
    assert spec["steps"][1]["kwargs"] == {"method": "PBE0"}
    assert src == before
