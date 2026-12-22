"""input_for: each constructor gets the SMILES form it builds best from.

rxembed's input is rewritten to the dative form of DELFIN's split (the
benchmark's winning input) and a SMILES written with arrows reaches
Molassembler charge-separated; everyone else builds from the SMILES as
written.  The same-molecule check is ``strict_key``: a rewrite that moved
charges but not atoms passes, and one that changed the molecule falls back
to ``as drawn``.
"""

import pytest

pytest.importorskip("rdkit")

from delfin.common.constructor_inputs import (  # noqa: E402
    AS_DRAWN,
    CHARGE_SEPARATED,
    DATIVE,
    charge_separate_dative,
    dative_from_spec,
    input_for,
    site_count,
    strict_key,
)
from delfin.common.external_builders import split_complex_smiles  # noqa: E402

# hand-written cases: Pt ammine, a Cp complex, a hydride, a chelate
PT_AMMINE = "[NH3+][Pt-2]([NH3+])(Cl)Cl"          # cisplatin, charge-separated (Ketcher's form)
PT_AMMINE_NEUTRAL = "[Pt](Cl)(Cl)([NH3])[NH3]"     # cisplatin, plain bonds
PT_AMMINE_DATIVE = "N->[Pt](<-N)(Cl)Cl"            # cisplatin, dative arrows
# Ferrocene: two eta5 cyclopentadienides, every ring carbon bound to iron.
FERROCENE = ("[Fe+2]12345%10%11%12%13%14.[CH-]1%20[CH]2=[CH]3[CH]4=[CH]5%20."
             "[CH-]%10%21[CH]%11=[CH]%12[CH]%13=[CH]%14%21")
HYDRIDE = "[PtH-2]([NH3+])(Cl)Cl"                 # explicit hydride on the metal
CHELATE = "Cl[Pt-2]1(Cl)[NH2+]CC[NH2+]1"          # Pt(en)Cl2, charge-separated


def _mol(smi):
    from rdkit import Chem

    m = Chem.MolFromSmiles(smi, sanitize=False)
    m.UpdatePropertyCache(strict=False)
    return m


def _same_formula_and_graph(a, b):
    """Two SMILES describe the same molecule: identical strict_key."""
    return strict_key(_mol(a)) == strict_key(_mol(b))


@pytest.mark.parametrize("smiles", [PT_AMMINE, PT_AMMINE_NEUTRAL, PT_AMMINE_DATIVE])
def test_rxembed_gets_the_dative_form_whatever_was_drawn(smiles):
    out = input_for("RXEMBED", smiles)
    assert out["form"] == DATIVE
    assert "->" in out["smiles"] and "[Pt+2]" in out["smiles"]
    assert _same_formula_and_graph(smiles, out["smiles"])
    # every polyhedron, and the SMILES as written if rxembed cannot read the dative form
    assert out["options"] == {"geometries": "all", "as_drawn": smiles}
    assert "4 sites" in out["polyhedra"]


def test_the_three_cisplatin_forms_give_one_dative_input():
    got = {input_for("rxembed", s)["smiles"]
           for s in (PT_AMMINE, PT_AMMINE_NEUTRAL, PT_AMMINE_DATIVE)}
    assert len(got) == 1


def test_a_geometry_list_or_default_overrides_the_polyhedra_rule():
    assert input_for("rxembed", PT_AMMINE, ["SPL"])["options"]["geometries"] == ["SPL"]
    assert input_for("rxembed", PT_AMMINE, "default")["options"]["geometries"] == "default"
    assert input_for("molassembler", PT_AMMINE, "default")["options"] == {"shapes": "default"}


def test_a_named_mode_is_said_in_words_not_spelled_out_letter_by_letter():
    """'default' once came back as the polyhedra "d, e, f, a, u, l, t"."""
    assert input_for("rxembed", PT_AMMINE, "default")["polyhedra"] == (
        "rxembed's default polyhedron for the site count it reads (4 sites)")
    assert input_for("rxembed", PT_AMMINE, "all")["polyhedra"] == input_for("rxembed", PT_AMMINE)["polyhedra"]
    assert input_for("rxembed", PT_AMMINE, ["SPL"])["polyhedra"] == "SPL"
    assert input_for("molassembler", PT_AMMINE, "default")["polyhedra"] == (
        "the shape Molassembler infers per metal centre (4 sites)")
    assert input_for("molassembler", PT_AMMINE, "all")["polyhedra"] == (
        input_for("molassembler", PT_AMMINE)["polyhedra"])


def test_hydride_ligand_dative():
    out = input_for("rxembed", HYDRIDE)
    assert out["form"] == DATIVE
    # the hydride ligand is written [H-] and reaches the metal as donor->metal
    assert "[H-]->" in out["smiles"]
    assert _same_formula_and_graph(HYDRIDE, out["smiles"])


def test_chelate_dative():
    out = input_for("rxembed", CHELATE)
    assert out["form"] == DATIVE
    # both en nitrogens reach the metal: four sites in all
    assert site_count(split_complex_smiles(CHELATE)) == 4
    assert out["smiles"].count("->") + out["smiles"].count("<-") == 4
    assert _same_formula_and_graph(CHELATE, out["smiles"])


def test_cp_hapto_faces_are_one_site_each():
    """Ferrocene: every ring carbon reaches iron by an arrow; the two faces are two sites."""
    out = input_for("rxembed", FERROCENE)
    assert out["form"] == DATIVE
    assert out["smiles"].count("->") + out["smiles"].count("<-") == 10
    assert _same_formula_and_graph(FERROCENE, out["smiles"])
    assert site_count(split_complex_smiles(FERROCENE)) == 2
    assert "2 sites" in out["polyhedra"]


def test_dative_from_spec_hydride():
    dative = dative_from_spec(split_complex_smiles(HYDRIDE))
    assert "[H-]" in dative and "->" in dative


def test_same_molecule_negative():
    """A different molecule must not share the key -- not even a lost hydrogen."""
    assert strict_key(_mol(PT_AMMINE)) != strict_key(_mol(CHELATE))
    assert strict_key(_mol(PT_AMMINE)) != strict_key(_mol("[NH2+][Pt-2]([NH3+])(Cl)Cl"))


def test_molassembler_keeps_the_charge_separated_form():
    out = input_for("molassembler", PT_AMMINE)
    assert out["form"] == AS_DRAWN and out["smiles"] == PT_AMMINE
    assert out["options"] == {"shapes": "all"}


def test_molassembler_gets_arrows_charge_separated_as_the_same_molecule():
    out = input_for("molassembler", PT_AMMINE_DATIVE)
    assert out["form"] == CHARGE_SEPARATED
    assert "->" not in out["smiles"] and "<-" not in out["smiles"]
    assert "[NH3+]" in out["smiles"] and "[Pt-2]" in out["smiles"]
    assert _same_formula_and_graph(PT_AMMINE_DATIVE, out["smiles"])


@pytest.mark.parametrize("tool", ["manta", "quick", "normal", "architector", "molsimplify",
                                  "mace", "metallogen", "mecobi"])
def test_every_other_tool_builds_the_smiles_as_written(tool):
    for smiles in (PT_AMMINE, PT_AMMINE_DATIVE):
        out = input_for(tool.upper(), smiles)
        assert out["form"] == AS_DRAWN and out["smiles"] == smiles and out["options"] == {}


def test_the_preview_texts_name_what_each_split_tool_builds():
    assert "4_square_planar" in input_for("metallogen", PT_AMMINE)["polyhedra"]
    assert "SP" in input_for("mace", PT_AMMINE)["polyhedra"]
    mecobi = input_for("mecobi", PT_AMMINE)
    assert "CN 4" in mecobi["polyhedra"] and "GFN2-xTB" in mecobi["polyhedra"]
    assert "0(0);1(0);2(0);3(0)" in mecobi["note"]


@pytest.mark.parametrize("smiles", ["", "not a smiles", "CCO", "Cl[Zn-2](Cl)(Cl)Cl.[Na+]"])
def test_an_input_the_rule_cannot_use_is_handed_on_as_written(smiles):
    for tool in ("rxembed", "molassembler", "mecobi", "manta"):
        out = input_for(tool, smiles)
        assert out["form"] == AS_DRAWN and out["smiles"] == smiles.strip()


def test_the_ketcher_editor_and_the_rule_share_one_charge_separation():
    from rdkit import Chem
    from delfin.dashboard import ketcher

    a = Chem.MolFromSmiles(PT_AMMINE_DATIVE)
    b = Chem.MolFromSmiles(PT_AMMINE_DATIVE)
    assert ketcher._charge_separate_dative(a) == charge_separate_dative(b) == 2
    assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b)
    assert _same_formula_and_graph(Chem.MolToSmiles(a), PT_AMMINE)


def test_the_rule_is_deterministic():
    assert [input_for("rxembed", FERROCENE) for _ in range(3)] == [input_for("rxembed", FERROCENE)] * 3
