"""ETKDG refuses what it would build wrongly, and AUTO's route does not plan it.

Independent review of #1799 (probe on the worktree): the organic route sent
every metal-free SMILES to ETKDG, and ETKDG built
  * hypervalent main-group centres without their shape (PF6-: F-P-F from 30
    to 177 degrees under UFF; SF6 left as raw distance-geometry coordinates),
    so every organic PF6- salt carried a broken anion;
  * both atropisomers of a CXSMILES that sets the axis (the canonical SMILES
    drops STEREOATROP), and both forms of an allene whose axis the SMILES
    sets (RDKit drops cumulene stereo when it reads);
  * nothing for an unreadable SMILES, which still counted as metal-free and
    changed its route against main.
Each is now one refusal (etkdg_builder.etkdg_refusal): the build raises it
as NotExpressible, and the route plans no ETKDG, so the rest of the route
(MANTA2, and Molassembler unless the SMILES sets stereo) builds as before.
"""
import pytest

pytest.importorskip("rdkit")

from delfin.common import auto_builder as ab  # noqa: E402
from delfin.common.etkdg_builder import (NotExpressible, etkdg_refusal,  # noqa: E402
                                         run_etkdg)

PF6_SALT = "C[N+](C)(C)C.F[P-](F)(F)(F)(F)F"
HYPERVALENT = [PF6_SALT, "F[P-](F)(F)(F)(F)F", "FS(F)(F)(F)(F)F", "ClP(Cl)(Cl)(Cl)Cl",
               "F[Xe](F)(F)F", "Cl[Te](Cl)(Cl)Cl", "FS(F)(F)F",
               "CC(=O)OI(OC(C)=O)c1ccccc1"]
ATROPISOMER = "Cc1cccc(Br)c1-c1c(C)cccc1I |wU:7.7|"
ALLENES = ["C/C=C=C/C", "CC=[C@]=CC"]
UNREADABLE = ["FCl(F)F", "c1cccc1", ""]
NO_FORCE_FIELD = ["c1cc[se]c1"]          # aromatic Se: neither MMFF94s nor UFF
# Ordinary organics ETKDG keeps building: tetrahedral P/S(VI), sulfoxide,
# nitro, ylide, iodoarene, BF4- salt, perchlorate, CO, a set R/S and E/Z.
BUILT = ["CS(C)(=O)=O", "CS(C)=O", "OP(=O)(O)O", "C[N+](=O)[O-]",
         "C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "Ic1ccccc1",
         "C[N+](C)(C)C.F[B-](F)(F)F", "[O-]Cl(=O)(=O)=O", "[C-]#[O+]",
         "C[C@H](N)C(=O)O", "C/C=C/C", "CC1=CC=CC=C1",
         "CP(C)(C)->B"]                  # a donor P: its dative pair counted once


@pytest.mark.parametrize("smiles", HYPERVALENT + [ATROPISOMER] + ALLENES + UNREADABLE
                         + NO_FORCE_FIELD)
def test_etkdg_refuses_it(smiles, tmp_path):
    assert etkdg_refusal(smiles)
    with pytest.raises(NotExpressible):
        run_etkdg(smiles, str(tmp_path))


@pytest.mark.parametrize("smiles", BUILT)
def test_ordinary_organics_are_not_refused(smiles):
    assert etkdg_refusal(smiles) is None, etkdg_refusal(smiles)


def test_the_refusal_names_the_cause():
    assert "hypervalent P" in etkdg_refusal(PF6_SALT)
    assert "atropisomer" in etkdg_refusal(ATROPISOMER)
    assert "cumulated" in etkdg_refusal(ALLENES[0])
    assert "cannot read" in etkdg_refusal(UNREADABLE[0])


def test_a_metal_keeps_its_own_message(tmp_path):
    cobalt = "[NH3][Co+2]([NH3])([NH3])([NH3])([NH3])([NH3])Cl"
    assert etkdg_refusal(cobalt) is None
    with pytest.raises(NotExpressible, match="metal"):
        run_etkdg(cobalt, str(tmp_path))


@pytest.mark.parametrize("smiles", HYPERVALENT + UNREADABLE + NO_FORCE_FIELD)
def test_the_route_plans_no_etkdg_and_keeps_the_old_one(smiles):
    installed = ["manta2", "molassembler"]
    notes = []
    tools = ab.route_constructors(smiles, installed, note=notes.append, environ={})
    assert "etkdg" not in tools
    assert tools == ab.route_constructors(
        smiles, installed, environ={"AUTO_ORGANIC_ROUTE": "no"})
    assert any("ETKDG not planned" in n for n in notes), notes


def test_a_set_atropisomer_builds_with_manta2_alone():
    tools = ab.route_constructors(ATROPISOMER, ["manta2", "molassembler"], environ={})
    assert tools == ["manta2"]


@pytest.mark.parametrize("smiles", BUILT)
def test_the_route_still_plans_etkdg_first(smiles):
    assert ab.route_constructors(smiles, ["manta2", "molassembler"],
                                 environ={})[0] == "etkdg"


def test_no_force_field_is_a_refusal_not_raw_coordinates(monkeypatch, tmp_path):
    from delfin.common import etkdg_builder as eb
    monkeypatch.setattr(eb, "_etkdg_force_field_setup",
                        lambda mol, opts: {"name": "none", "props": None,
                                           "max_iters": 0})
    with pytest.raises(NotExpressible, match="no force field"):
        run_etkdg("CCO", str(tmp_path))


def test_a_refused_smiles_that_sets_stereo_leaves_molassembler_out():
    # User decision 1.1.2027: a refused SMILES builds on the old route, and
    # with stereo set that route leaves Molassembler out (it enumerates every
    # stereoisomer instead of keeping the one the SMILES sets).
    chiral_salt = "C[C@H]([NH3+])c1ccccc1.F[P-](F)(F)(F)(F)F"
    assert etkdg_refusal(chiral_salt)
    assert ab.route_constructors(chiral_salt, ["manta2", "molassembler"],
                                 environ={}) == ["manta2"]
