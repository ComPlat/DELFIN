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
