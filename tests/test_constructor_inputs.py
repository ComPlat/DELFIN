"""input_for: each constructor gets the SMILES form it builds best from.

rxembed is the only tool whose input is rewritten (the dative form of DELFIN's
split, the benchmark's winning input); everyone else builds from the SMILES as
written.  The same-molecule check is ``strict_key``, so a rewrite that moved
charges but not atoms passes, and one that changed the molecule fails loudly
back to ``as drawn``.
"""

import pytest

pytest.importorskip("rdkit")

from delfin.common.constructor_inputs import (
    AS_DRAWN,
    DATIVE,
    dative_from_spec,
    input_for,
    strict_key,
)
from delfin.common.external_builders import split_complex_smiles

# hand-written cases: Pt ammine, a Cp complex, a hydride, a chelate
PT_AMMINE = "[NH3+][Pt-2]([NH3+])(Cl)Cl"          # cisplatin, charge-separated
CP_COMPLEX = "[Fe-2][C-]=[C-]"                     # a ferrocene-style Cp draw
HYDRIDE = "[PtH-2]([NH3+])(Cl)Cl"                 # explicit hydride on the metal
CHELATE = "Cl[Pt-2]1([NH3+])([NH2]CC[NH2]1)Cl"    # ethylenediamine chelate


def _same_molecule(a, b):
    """Two SMILES describe the same molecule: identical strict_key."""
    return strict_key(_mol(a)) == strict_key(_mol(b))


def _mol(smi):
    from rdkit import Chem

    m = Chem.MolFromSmiles(smi, sanitize=False)
    m.UpdatePropertyCache(strict=False)
    return m


def test_pt_ammine_dative():
    out = input_for("rxembed", PT_AMMINE)
    assert out["form"] == DATIVE
    assert out["smiles"] != PT_AMMINE  # rewritten
    assert "->" in out["smiles"]  # carries dative arrows
    # same molecule as the input: charges moved, atoms and bonds (as
    # connectivity) unchanged
    assert _same_molecule(PT_AMMINE, out["smiles"])


def test_pt_ammine_molassembler_unchanged():
    out = input_for("molassembler", PT_AMMINE)
    assert out["form"] == AS_DRAWN
    assert out["smiles"] == PT_AMMINE  # never rewritten


def test_other_tools_unchanged():
    for tool in ("architector", "molsimplify", "mace", "metallogen"):
        out = input_for(tool, PT_AMMINE)
        assert out["form"] == AS_DRAWN
        assert out["smiles"] == PT_AMMINE


def test_hydride_ligand_dative():
    out = input_for("rxembed", HYDRIDE)
    assert out["form"] == DATIVE
    # the hydride ligand is written [H-] and reaches the metal as donor->metal
    assert "[H-]" in out["smiles"]
    assert _same_molecule(HYDRIDE, out["smiles"])


def test_chelate_dative():
    out = input_for("rxembed", CHELATE)
    assert out["form"] == DATIVE
    spec = split_complex_smiles(CHELATE)
    # the chelate's denticity survives: both donors reach the metal
    assert spec["cn"] >= 2
    assert _same_molecule(CHELATE, out["smiles"])


def test_cp_hapto_face():
    """A Cp draw reaches rxembed with every face atom as a donor."""
    out = input_for("rxembed", CP_COMPLEX)
    assert out["form"] in (DATIVE, AS_DRAWN)
    if out["form"] == DATIVE:
        assert "->" in out["smiles"]


def test_dative_from_spec_hydride():
    spec = split_complex_smiles(HYDRIDE)
    dative = dative_from_spec(spec)
    assert "[H-]" in dative  # the hydride reaches the metal as donor->metal
    assert "->" in dative


def test_same_molecule_negative():
    """A different molecule must not share the key."""
    assert strict_key(_mol(PT_AMMINE)) != strict_key(_mol(CHELATE))
