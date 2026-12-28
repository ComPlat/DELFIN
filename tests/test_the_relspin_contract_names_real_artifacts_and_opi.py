"""The orca_relspin_opi contract must name real artifacts and declare opi.

The registered capability advertised ``produces=("result.json",)`` — a tag
outside the documented capability vocabulary of ``delfin/tools/_spec.py``
(geometry, gbw, hessian, ensemble, densities, molden/wfn, qc_output,
property_json, json_report, docx_report) — and no ``result.json`` artifact is
ever written: the adapter returns its values in ``StepResult.data``.  A
downstream spec asking for ``result.json`` would never be satisfied, and the
spec planner's "who produces this?" hint could never match this step.  It
also declared ``requires_python=()`` although all three build paths import
``opi`` (``from opi.core import Calculator`` / ``from opi.input import
Input``), unlike its siblings ``orca_eprnmr_opi`` / ``orca_solv_free_opi``
which declare ``("opi",)``.

Red on main for exactly that reason: the registry contract shows
``['result.json']`` and ``[]``.  Driven through the registry — the surface
the spec planner and ``probe`` actually read.
"""
from delfin.tools._registry import get

VOCABULARY = {
    "geometry", "gbw", "hessian", "ensemble", "densities", "molden", "wfn",
    "qc_output", "property_json", "json_report", "docx_report",
}


def test_relspin_produces_are_vocabulary_tags():
    contract = get("orca_relspin_opi").contract()
    assert set(contract.produces) <= VOCABULARY, (
        f"capability tags {contract.produces!r} outside the documented "
        f"vocabulary of delfin/tools/_spec.py; nothing named "
        f"'result.json' is ever written by this adapter"
    )
    # Exact-set, not a subset: a tag silently dropped from the contract
    # (e.g. property_json) must fail here — a subset check would stay green
    # and a drop_constant_element mutant on the tuple would survive.
    assert set(contract.produces) == {"qc_output", "property_json"}, (
        f"produces={contract.produces!r} is missing a declared artifact; "
        "the contract must keep BOTH — qc_output (the .out the run wrote) "
        "and property_json (where the readers read D/E back)"
    )
    assert "qc_output" in contract.produces, contract.produces
    assert "property_json" in contract.produces, contract.produces


def test_relspin_declares_opi_as_a_python_requirement():
    contract = get("orca_relspin_opi").contract()
    # Every build path (rel_sp / zfs / soc_tddft) imports opi; the sibling
    # adapters orca_eprnmr_opi and orca_solv_free_opi already declare it.
    assert "opi" in contract.requires_python, (
        f"requires_python={contract.requires_python!r} but the build paths "
        "import opi — probe() would report the tool ready without it"
    )


def test_registry_contract_is_what_each_changed_adapter_module_declares():
    """The registry must serve what the changed adapter modules declare.

    Drives the three changed product modules directly (module import plus the
    adapter class's own declaration), so the test reads the real component and
    not a stand-in: a contract edited only in the registry — or in a copy of
    the adapter — fails here.  Red on main for the relspin module: it declared
    ``produces=("result.json",)`` and ``requires_python=()``, both outside the
    vocabulary/requirement the registry must serve.  The two sibling adapters
    are the control case: they already declared correctly on main, so their
    assertions pass on both sides and measure no change.
    """
    import delfin.tools.adapters.orca_eprnmr_opi as eprnmr_mod
    import delfin.tools.adapters.orca_relspin_opi as relspin_mod
    import delfin.tools.adapters.orca_solv_free_opi as solv_free_mod

    # The declaration the bundle changed — vocabulary tags + opi requirement,
    # read off the adapter class in the changed module itself.
    assert relspin_mod.OrcaRelSpinOpiAdapter.produces == (
        "qc_output", "property_json",
    ), (
        "relspin module declares "
        f"{relspin_mod.OrcaRelSpinOpiAdapter.produces!r}; 'result.json' is "
        "outside the documented vocabulary and is never written"
    )
    assert relspin_mod.OrcaRelSpinOpiAdapter.requires_python == ("opi",), (
        "relspin module declares requires_python="
        f"{relspin_mod.OrcaRelSpinOpiAdapter.requires_python!r} but every "
        "build path imports opi"
    )

    # No drift between what the module declares and what the registry serves.
    served = get("orca_relspin_opi").contract()
    assert served.produces == frozenset(
        relspin_mod.OrcaRelSpinOpiAdapter.produces
    ), (
        f"registry serves {served.produces!r} but the module declares "
        f"{relspin_mod.OrcaRelSpinOpiAdapter.produces!r}"
    )
    assert served.requires_python == frozenset(
        relspin_mod.OrcaRelSpinOpiAdapter.requires_python
    )

    # Control (green on main and on the branch): the sibling adapters kept
    # their declarations — these assert the fixed component, not a change.
    assert eprnmr_mod.OrcaEprNmrOpiAdapter.produces == (
        "qc_output", "property_json",
    )
    assert eprnmr_mod.OrcaEprNmrOpiAdapter.requires_python == ("opi",)
    assert solv_free_mod.OrcaSolvFreeOpiAdapter.produces == ("qc_output",)
    assert solv_free_mod.OrcaSolvFreeOpiAdapter.requires_python == ("opi",)
    for name, cls in (
        ("orca_eprnmr_opi", eprnmr_mod.OrcaEprNmrOpiAdapter),
        ("orca_solv_free_opi", solv_free_mod.OrcaSolvFreeOpiAdapter),
    ):
        served = get(name).contract()
        assert served.produces == frozenset(cls.produces), name
        assert served.requires_python == frozenset(cls.requires_python), name
