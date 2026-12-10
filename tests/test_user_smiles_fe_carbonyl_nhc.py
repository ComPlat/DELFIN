"""The Fe(CO)3(NHC)2 CN=5 entries of the user-SMILES regression anchors.

Split out of test_user_smiles_suite.py (2026-12-08): the suite's own cost
table records the three Fe(CO)3(NHC)2 CN=5 variants at 6.4-6.6 s per
build, and the determinism test genuinely needs a second build, so its
slowest case measured 66.0 s of call time in the --durations table and the
whole file 81.1 s in CI.  The remedy the parent docstring already used
twice ("own file (see above)", for the Ir and Fe/Sc entries) applies to
the next cost class: the three variants live here alone, so the slowest
one no longer rides on the parent file's budget.

The assertions are those of the parent suite (all five tests); only the budget
context moved.  Nothing reads this machine: the converter is driven on
in-memory SMILES, and no host facility is asked for.
"""
from __future__ import annotations

import pytest

from delfin.smiles_converter import smiles_to_xyz_isomers

ENTRIES = [
    dict(
        name="Fe(CO)3(NHC)2 CN=5 — neutral C",
        smiles=(
            "O#[C][Fe-2]([C]#O)(C1=[N+](C)C=CN1C)([C]#O)"
            "C2=[N+](C)C=CN2C"
        ),
        min_isomers=3,
        required_label_fragments=["C0-C0-ax", "C1-C1-ax"],
        forbidden_label_fragments=[],
    ),
    dict(
        name="Fe(CO)3(NHC)2 CN=5 — [C+]/[Fe-3] variant",
        smiles=(
            "O#[C+][Fe-3]([C+]#O)(C1=[N+](C)C=CN1C)([C+]#O)"
            "C2=[N+](C)C=CN2C"
        ),
        min_isomers=3,
        required_label_fragments=["C0-C0-ax", "C1-C1-ax"],
        forbidden_label_fragments=[],
    ),
    dict(
        name="Fe(CO)3(NHC)2 CN=5 — [C+]/[Fe-5] variant",
        smiles=(
            "O#[C+][Fe-5]([C+]#O)(C1=[N+](C)C=CN1C)([C+]#O)"
            "C2=[N+](C)C=CN2C"
        ),
        min_isomers=3,
        required_label_fragments=["C0-C0-ax", "C1-C1-ax"],
        forbidden_label_fragments=[],
    ),
]

pytestmark = pytest.mark.slow


def _run(smi: str):
    res, err = smiles_to_xyz_isomers(
        smi,
        apply_uff=True,
        deterministic=True,
        collapse_label_variants=True,
    )
    assert err is None, f"smiles_to_xyz_isomers returned error: {err}"
    return res


# One build, shared by the tests that only read it; determinism is the one
# property that genuinely needs a second build, as in the parent suite.
_BUILD_CACHE: dict = {}


def _built(smi: str):
    if smi not in _BUILD_CACHE:
        _BUILD_CACHE[smi] = _run(smi)
    return _BUILD_CACHE[smi]


@pytest.mark.timeout(120)
@pytest.mark.parametrize("entry", ENTRIES)
def test_min_isomer_floor(entry):
    """The output must contain at least ``min_isomers`` distinct entries."""
    res = _built(entry["smiles"])
    assert len(res) >= entry["min_isomers"], (
        f"{entry['name']!r}: {len(res)} < {entry['min_isomers']}"
    )


@pytest.mark.timeout(120)
@pytest.mark.parametrize("entry", ENTRIES)
def test_required_labels_present(entry):
    """Each required label fragment must appear in the output labels."""
    res = _built(entry["smiles"])
    labels = [l for _, l in res]
    for needle in entry["required_label_fragments"]:
        assert any(needle in l for l in labels), (
            f"{entry['name']!r}: required fragment {needle!r} missing"
        )


@pytest.mark.timeout(120)
@pytest.mark.parametrize("entry", ENTRIES)
def test_forbidden_labels_absent(entry):
    """Forbidden label fragments must never appear in the output."""
    res = _built(entry["smiles"])
    labels = [l for _, l in res]
    for needle in entry["forbidden_label_fragments"]:
        offenders = [l for l in labels if needle in l]
        assert not offenders, (
            f"{entry['name']!r}: forbidden fragment {needle!r} "
            f"appeared in {offenders}"
        )


@pytest.mark.timeout(120)
@pytest.mark.parametrize("entry", ENTRIES)
def test_determinism_across_runs(entry):
    """Two consecutive runs must return the same (sorted) label set and count.

    The assertions are unchanged from the parent suite; the DEADLINE is
    what moved.  Two builds per entry measure ~13 s against the suite's
    default 300 s per-test deadline: reachable, but the slowest case read
    as 66 s of call time inside a file whose other entries made the whole
    file slow, so the entry class lives here alone.
    """
    r1 = _built(entry["smiles"])
    r2 = _run(entry["smiles"])
    s1 = sorted(l for _, l in r1)
    s2 = sorted(l for _, l in r2)
    assert s1 == s2, (
        f"{entry['name']!r} not deterministic:\n  run1: {s1}\n  run2: {s2}"
    )
    assert len(r1) == len(r2), (
        f"{entry['name']!r}: count drift {len(r1)} vs {len(r2)}"
    )


@pytest.mark.timeout(120)
@pytest.mark.parametrize("entry", ENTRIES)
def test_topology_invariants_for_every_output(entry):
    """Every output XYZ must pass the graph-based topology gate.

    The fifth test the parent suite ran on these entries; moving them out
    without it would have dropped the one check on the built geometry.
    """
    from rdkit import Chem
    from delfin.smiles_converter import (
        _verify_topology_from_graph,
        _normalize_metal_smiles,
    )

    smi = entry["smiles"]
    norm = _normalize_metal_smiles(smi) or smi
    mol = Chem.MolFromSmiles(norm)
    if mol is None:
        pytest.skip(f"{entry['name']!r}: SMILES failed to parse for template")
    mol = Chem.AddHs(mol)

    for xyz, lbl in _built(smi):
        assert _verify_topology_from_graph(xyz, mol), (
            f"{entry['name']!r}: output isomer {lbl!r} fails graph gate"
        )
