"""A hydride written as an atom of its own keeps its charge in every DELFIN reading.

Up to RDKit 2025.09.1 the default parse removes a terminal H atom
and adds it to its neighbour's H count (RemoveHs, removeHydrides=True); for
a hydride written as an atom ([H-]->[Fe+2], [H-][Fe+2]) it drops the H's
minus with it.  From 2025.09.2 on the charged H stays an atom: the charge is
right, but the H is a sixth neighbour of the metal, so WEDDELL's d8
polyhedron check still lost the centre and the converted-geometry check
reported an H count.  A proton written on a metal loses its plus on every
release.  These tests read RDKit's behaviour from RDKit itself and hold
the readings to the bracket form on every release.  With the loss, the
complex read one unit too positive and the metal one oxidation state
too high (measured 02.01.2027 on main 93d247963): [FeH(NH3)5]+ written
[H-]->[Fe+2](<-N)x5 came out Fe(III) d5 with a CONTROL shift of -1 and seven
OCCUPIER candidates instead of Fe(II) d6 with three; Pt(II) read Pt(III),
Ru(0) read Ru(I); WEDDELL's d8 polyhedron check lost the centre; the scheme
check put +2 on a +1 species.  One reader
(:func:`delfin.manta._oxidation_state.mol_keeping_hydride_charge`) folds
such a hydride into the metal with its charge, as the bracket form [FeH+]
that every reader already read right.  A hydride counts as H- and raises
the metal's oxidation state by one (IUPAC 2016 oxidation-state rules,
Karen et al.).
"""
from __future__ import annotations

import sys

import numpy as np
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem  # noqa: E402

import delfin.manta._oxidation_state as OXS  # noqa: E402
# read through the module, so a test fails on its own assertion, not at collection, on a tree without it
_READER = getattr(OXS, "mol_keeping_hydride_charge", None)


def mol_keeping_hydride_charge(smi):
    assert _READER is not None, "delfin.manta._oxidation_state.mol_keeping_hydride_charge is missing"
    return _READER(smi)


FE_DATIVE = "[H-]->[Fe+2](<-N)(<-N)(<-N)(<-N)<-N"
FE_CHARGE_SEP = "[H-][Fe+2](<-N)(<-N)(<-N)(<-N)<-N"
FE_BRACKET = "[FeH+](<-N)(<-N)(<-N)(<-N)<-N"
FE_H_ATOM = "[H][Fe+](<-N)(<-N)(<-N)(<-N)<-N"
PT_DATIVE = "[H-]->[Pt+2](<-[Cl-])(<-P(C)(C)C)<-P(C)(C)C"
PT_BRACKET = "[PtH](Cl)(<-P(C)(C)C)<-P(C)(C)C"
RU_DATIVE = "[H-]->[Ru](<-[C-]#[O+])<-[C-]#[O+]"
RU_BRACKET = "[RuH-](<-[C-]#[O+])<-[C-]#[O+]"
# HRh(PMe3)4, Rh(I) d8: four heavy donors, the H not counted by the geometry
RH_DATIVE = "[H-]->[Rh+](<-P(C)(C)C)(<-P(C)(C)C)(<-P(C)(C)C)<-P(C)(C)C"
RH_BRACKET = "[RhH](<-P(C)(C)C)(<-P(C)(C)C)(<-P(C)(C)C)<-P(C)(C)C"
# a deuteride next to explicit [H] atoms, so the reader does look at it (and must leave the isotope alone)
FE_DEUTERIDE = "[2H-]->[Fe+2](<-N)(<-N)(<-N)(<-N)<-N([H])([H])[H]"
PT_STEREO = "[H-]->[Pt+2](<-[Cl-])(<-P(C)(C)C)<-N[C@@H](C)c1ccccc1"
# [RhH2(PMe3)3]+, Rh(III) d6 cis-dihydride: two terminal M-H
RH2_DATIVE = "[H-]->[Rh+3](<-[H-])(<-P(C)(C)C)(<-P(C)(C)C)<-P(C)(C)C"


def _sig(mol):
    return (Chem.MolToSmiles(mol), Chem.GetFormalCharge(mol),
            [(a.GetSymbol(), a.GetFormalCharge(), a.GetTotalNumHs()) for a in mol.GetAtoms()])


# ----------------------------------------------------------------- the reader

@pytest.mark.parametrize("written, bracket", [
    (FE_DATIVE, FE_BRACKET),
    (FE_CHARGE_SEP, FE_BRACKET),
    ("[Fe+2](<-[H-])(<-N)(<-N)(<-N)(<-N)<-N", FE_BRACKET),
    (PT_DATIVE, "[PtH+](<-[Cl-])(<-P(C)(C)C)<-P(C)(C)C"),
    (RU_DATIVE, RU_BRACKET),
    ("[H-]->[Ir+3](<-[H-])(<-P(C)(C)C)<-P(C)(C)C", "[IrH2+](<-P(C)(C)C)<-P(C)(C)C"),
    (RH_DATIVE, RH_BRACKET),
    # an aromatic ligand keeps its aromaticity
    ("[H-]->[Fe+2](<-n1ccccc1)(<-N)(<-N)(<-N)<-N", "[FeH+](<-n1ccccc1)(<-N)(<-N)(<-N)<-N"),
    # a stereocentre in a ligand keeps its configuration
    (PT_STEREO, "[PtH+](<-[Cl-])(<-P(C)(C)C)<-N[C@@H](C)c1ccccc1"),
    # a terminal and a bridging hydride in one complex: the terminal one folds, the bridge stays an atom
    ("[H-]->[Fe+2](<-N)(<-N)(<-N)<-[H-]->[Fe+2](<-N)(<-N)(<-N)<-N",
     "[FeH+](<-N)(<-N)(<-N)<-[H-]->[Fe+2](<-N)(<-N)(<-N)<-N"),
])
def test_a_hydride_written_as_an_atom_reads_as_its_bracket_form(written, bracket):
    # the reader gives the bracket form on every RDKit; the default parse either lost +1 per
    # terminal hydride (RDKit up to 2025.09.1) or keeps the hydride as a charged atom
    # (from 2025.09.2 on), never anything else
    assert _sig(mol_keeping_hydride_charge(written)) == _sig(Chem.MolFromSmiles(bracket))
    lost = Chem.GetFormalCharge(Chem.MolFromSmiles(written)) - Chem.GetFormalCharge(Chem.MolFromSmiles(bracket))
    assert lost in (0, written.count("[H-]") - written.count("<-[H-]->")), lost


def test_a_ligand_stereocentre_survives_the_fold():
    read = Chem.MolToSmiles(mol_keeping_hydride_charge(PT_STEREO))
    assert "@" in read
    assert read == Chem.MolToSmiles(Chem.MolFromSmiles("[PtH+](<-[Cl-])(<-P(C)(C)C)<-N[C@@H](C)c1ccccc1"))
    assert read != Chem.MolToSmiles(Chem.MolFromSmiles("[PtH+](<-[Cl-])(<-P(C)(C)C)<-N[C@H](C)c1ccccc1"))


def test_a_proton_written_on_a_metal_folds_with_its_charge():
    # [H+][Co-](CO)4 is HCo(CO)4 written charge-separated: the default parse keeps the Co minus
    # and drops the plus (net -1); folded, it reads as [CoH](CO)4, neutral, as written
    written = "[H+][Co-](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"
    bracket = "[CoH](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"
    assert Chem.GetFormalCharge(Chem.MolFromSmiles(written)) == -1
    assert _sig(mol_keeping_hydride_charge(written)) == _sig(Chem.MolFromSmiles(bracket))
    assert Chem.GetFormalCharge(mol_keeping_hydride_charge(written)) == 0


@pytest.mark.parametrize("smiles", [
    FE_BRACKET, FE_H_ATOM, "[H-].[Na+]", "[BH4-]", "[2H-]->[Fe+2]", "[Fe+2]<-[H-]->[Fe+2]", FE_DEUTERIDE,
    "[H]C([H])([H])[H]", "[H][H]", "[Hf+4].[Cl-].[Cl-].[Cl-].[Cl-]", "[Hg](C)C",
    "N->[Pt+2](<-N)(Cl)Cl", "[H][C@@](F)(Cl)Br", "c1ccncc1", "[H-][C+](C)C",
    "C1=CC2=CC=CC3=C2[N+](=C1)[Pd-2]1([Se]3)[Se]C2=C3C(=CC=C2)C=CC=[N+]31",
])
def test_every_other_smiles_reads_exactly_as_the_default_parse(smiles):
    # [FeH+], [H][Fe+] and a free [H-] were read right before and stay byte for byte;
    # an isotope or a bridging H is kept as an atom, as the default parse keeps it, and an H
    # on a non-metal is read as RDKit reads it
    default, read = Chem.MolFromSmiles(smiles), mol_keeping_hydride_charge(smiles)
    assert Chem.MolToMolBlock(read) == Chem.MolToMolBlock(default)
    assert _sig(read) == _sig(default)


def test_an_unreadable_smiles_stays_unreadable():
    assert mol_keeping_hydride_charge("not a smiles") is None
    assert mol_keeping_hydride_charge("[H-]->[B](F)(F)F") is None     # no metal, not folded


# ----------------------------------------------------------------- OCCUPIER d count

def _parent(smiles, charge):
    from delfin.occupier_dcount_source import parent_from_smiles
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "ok", info
    return info


def _candidates(smiles, charge):
    from delfin.occupier_dcount_source import dcount_resolution
    info = _parent(smiles, charge)
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": charge}
    seq, note = dcount_resolution(config, 0, None)
    assert seq is not None, note
    return [(e.get("m"), e.get("BS")) for e in seq]


@pytest.mark.parametrize("smiles, charge, os_, d", [
    (FE_DATIVE, 1, 2, 6), (FE_CHARGE_SEP, 1, 2, 6), (FE_BRACKET, 1, 2, 6), (FE_H_ATOM, 1, 2, 6),
    (PT_DATIVE, 0, 2, 8), (PT_BRACKET, 0, 2, 8),
    (RU_DATIVE, -1, 0, 8), (RU_BRACKET, -1, 0, 8),
    # a deuteride is not folded (the isotope stays an atom, as by default) and still reads as D-
    ("[2H-]->[Fe+2](<-N)(<-N)(<-N)(<-N)<-N", 1, 2, 6), (FE_DEUTERIDE, 1, 2, 6),
])
def test_the_dcount_parent_reads_the_hydride_as_h_minus(smiles, charge, os_, d):
    # red before: the dative and charge-separated forms read Fe(III) d5, Pt(III) d7, Ru(I) d7
    info = _parent(smiles, charge)
    assert (info["os"], info["d"]) == (os_, d), info
    assert int(info.get("charge_shift") or 0) == 0, info      # the SMILES is the CONTROL species


def test_a_dative_hydride_gets_the_candidates_of_its_bracket_form():
    # red before: Fe 7 candidates (d5 with a -1 shift) instead of 3, Pt 5 instead of 2
    fe = _candidates(FE_DATIVE, 1)
    assert fe == _candidates(FE_BRACKET, 1)
    assert [m for m, _bs in fe] == [1, 3, 5] and len(fe) == 3
    pt = _candidates(PT_DATIVE, 0)
    assert pt == _candidates(PT_BRACKET, 0)
    assert [m for m, _bs in pt] == [1, 3] and len(pt) == 2


# ----------------------------------------------------------------- WEDDELL d count / polyhedron

@pytest.fixture
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)


def _cn4(metal, donors, kind, d=2.20):
    if kind == "sp4":
        pts = [(d, 0, 0), (-d, 0, 0), (0, d, 0), (0, -d, 0)]
    else:
        t = d / np.sqrt(3.0)
        pts = [(t, t, t), (t, -t, -t), (-t, t, -t), (-t, -t, t)]
    return [metal] + list(donors), np.array([[0, 0, 0]] + pts, float)


@pytest.mark.parametrize("smiles", [RH_DATIVE, RH_BRACKET])
def test_a_d8_hydride_built_tetrahedral_is_flagged_in_every_spelling(smiles, _no_crystal_data):
    # red before for the dative form: read Rh(II) d7, so the d8 check dropped out silently
    from delfin.weddell.detectors import dcount_polyhedron as DCP
    syms, P = _cn4("Rh", ["P", "P", "P", "P"], "td4")
    res = DCP.analyze_dcount_poly(syms, P, smiles)
    assert res["n_flagged"] == 1, res
    assert (res["flags"][0]["os"], res["flags"][0]["d"]) == (1, 8)
    syms, P = _cn4("Rh", ["P", "P", "P", "P"], "sp4")
    assert DCP.analyze_dcount_poly(syms, P, smiles)["n_flagged"] == 0


# ----------------------------------------------------------------- scheme check

def test_a_scheme_species_with_a_dative_hydride_carries_its_own_charge():
    from delfin.lab.scheme_check import _species, check_scheme
    sp = _species(FE_DATIVE)
    # red before: charge +2, formula H16FeN5+2
    assert (sp["charge"], sp["formula"]) == (1, "H16FeN5+")
    assert (sp["charge"], sp["formula"]) == (_species(FE_BRACKET)["charge"], _species(FE_BRACKET)["formula"])
    v = check_scheme({"reactants": ["[Fe+2](<-N)(<-N)(<-N)(<-N)<-N", "[H-]"], "products": [FE_DATIVE]})
    assert v["ok"] is True, v["reasons"]                      # +2 - 1 = +1 on both sides


# ----------------------------------------------------------------- converted-geometry check

_RU_XYZ = """6

Ru 0.000 0.000 0.000
H 0.000 0.000 1.600
C 1.900 0.000 0.000
O 3.050 0.000 0.000
C -1.900 0.000 0.000
O -3.050 0.000 0.000
"""


def _fe_xyz():
    """[FeH(NH3)5]+: octahedral Fe, the hydride on -z, three H per ammine N."""
    rows = [("Fe", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, -1.55)]
    for x, y, z in ((2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0), (0, -2.0, 0), (0, 0, 2.0)):
        v = np.array([x, y, z], float)
        u = v / np.linalg.norm(v)
        a = np.cross(u, [0.0, 0.0, 1.0] if abs(u[2]) < 0.9 else [1.0, 0.0, 0.0])
        a /= np.linalg.norm(a)
        b = np.cross(u, a)
        rows.append(("N", *v))
        for k in range(3):
            t = 2.0 * np.pi * k / 3.0
            h = v + 0.34 * u + 0.95 * (np.cos(t) * a + np.sin(t) * b)
            rows.append(("H", *h))
    return "%d\n\n" % len(rows) + "".join("%s %.4f %.4f %.4f\n" % r for r in rows)


_CO_PROTON = "[H+][Co-](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"
_CO_BRACKET = "[CoH](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"
# [HFe(CO)4]-: the proton on a charged metal, so the charge check runs (it runs only on a net charge)
_FE_PROTON = "[H+][Fe-2](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"


def _hm_co4_xyz(metal):
    """H-M(CO)4 as a trigonal bipyramid, the H axial."""
    rows = [(metal, 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.55),
            ("C", 0.0, 0.0, -1.80), ("O", 0.0, 0.0, -2.95)]
    for k in range(3):
        t = 2.0 * np.pi * k / 3.0
        c, s = np.cos(t), np.sin(t)
        rows += [("C", 1.80 * c, 1.80 * s, 0.0), ("O", 2.95 * c, 2.95 * s, 0.0)]
    return "%d\n\n" % len(rows) + "".join("%s %.4f %.4f %.4f\n" % r for r in rows)


@pytest.mark.parametrize("smiles, xyz", [
    (RU_DATIVE, _RU_XYZ),
    # ammines bracketed: an unbracketed donor adds an h_ambiguity note, which skips the charge check
    ("[H-]->[Fe+2](<-[NH3])(<-[NH3])(<-[NH3])(<-[NH3])<-[NH3]", _fe_xyz()),
    # a proton written on a metal loses its plus in the default parse on every RDKit: the first
    # reading (neutral HCo(CO)4 read as -1) and the second ([HFe(CO)4]- read as -2) each give a
    # charge finding when they go back to the default parse
    (_CO_PROTON, _hm_co4_xyz("Co")),
    (_FE_PROTON, _hm_co4_xyz("Fe")),
])
def test_the_converted_geometry_check_reads_the_hydride_charge_one_way(smiles, xyz):
    # both charge readings of check_converted_complex go through the one reader: a
    # dative hydride gives no charge finding (a reader change in one of them would)
    from delfin.smiles_converter import check_converted_complex
    kinds = {f["kind"] for f in check_converted_complex(smiles, xyz)}
    assert "charge" not in kinds and "atom_count" not in kinds and "h_count" not in kinds, kinds


# ----------------------------------------------------------------- WEDDELL terminal-hydride axis

def _graph_h_on(smiles, metal):
    """H atoms the DEFAULT parse keeps in the graph on *metal*: 0 when this RDKit folds a terminal
    hydride into the metal's H count (up to 2025.09.1), one per hydride when it keeps the
    charged H as an atom (from 2025.09.2 on).  Read from RDKit itself, not from a version number."""
    return sum(1 for a in Chem.MolFromSmiles(smiles).GetAtoms()
               if a.GetAtomicNum() == 1 and any(n.GetSymbol() == metal for n in a.GetNeighbors()))


@pytest.mark.parametrize("smiles", [FE_DATIVE, FE_CHARGE_SEP, FE_BRACKET, FE_H_ATOM])
def test_a_terminal_hydride_is_one_contact_in_every_spelling(smiles, monkeypatch):
    # default on: one terminal contact for every spelling on every RDKit
    from delfin.weddell.detectors import find_hydride_donor as HY
    monkeypatch.delenv("WEDDELL2_TERMINAL_HYDRIDE", raising=False)
    got = HY.hydride_contacts_from_smiles(smiles)
    assert [(c["mode"], c["metal"]) for c in got] == [("mh", "Fe")], got
    # opt-out (=0): the axis as before -- only the H atoms RDKit itself keeps in the graph
    monkeypatch.setenv("WEDDELL2_TERMINAL_HYDRIDE", "0")
    off = HY.hydride_contacts_from_smiles(smiles)
    assert [(c["mode"], c["metal"]) for c in off] == [("mh", "Fe")] * _graph_h_on(smiles, "Fe"), off


def _rh2_frame(h_long):
    """Rh with a cis pair of terminal H (1.55 A and *h_long*) and three P."""
    syms = ["Rh", "H", "H", "P", "P", "P"]
    P = np.array([[0, 0, 0], [0, 0, 1.55], [h_long, 0, 0], [-2.3, 0, 0], [0, 2.3, 0], [0, -2.3, 0]], float)
    return syms, P


def test_a_dihydride_is_two_measured_m_h_contacts(monkeypatch):
    # the review case ex_0571 (RhH2): two contacts from the SMILES, and each H measured on its own;
    # before, the build side kept one contact per metal and measured only the shortest M-H
    from delfin.weddell.detectors import find_hydride_donor as HY
    _mu, _lo, hi, _src = HY.prior_band("Rh", "mh")
    reach = HY._HYDRIDE_TOL * (HY._COV.get("Rh", 1.5) + HY._COV["H"])
    h_long = min(hi + HY._PRIOR_PAD + 0.10, reach - 0.05)
    assert h_long > hi + HY._PRIOR_PAD                        # the long H is outside the band, still in reach
    syms, P = _rh2_frame(h_long)
    monkeypatch.setenv("WEDDELL2_TERMINAL_HYDRIDE", "0")
    off = HY.detect_build_contacts(syms, P, RH2_DATIVE)      # opt-out: the per-metal path as before,
    assert off == ([{"mode": "mh", "m": 0, "l": None, "metal": "Rh"}]  # one contact at most, on an
                   if _graph_h_on(RH2_DATIVE, "Rh") else []), off    # RDKit that keeps the H atoms
    monkeypatch.delenv("WEDDELL2_TERMINAL_HYDRIDE", raising=False)   # default
    assert len(HY.hydride_contacts_from_smiles(RH2_DATIVE)) == 2
    contacts = HY.detect_build_contacts(syms, P, RH2_DATIVE)
    assert sorted(c["l"] for c in contacts) == [1, 2], contacts
    ins = HY.inspect_hydride(syms, P, RH2_DATIVE)
    assert ins["n_contacts"] == 2
    assert [a["where"] for a in ins["anoms"]] == ["Rh0-H2"], ins["anoms"]
    assert ins["anoms"][0]["type"] == "hydride-too-long"
    worst = HY.manifold_worst_hydride([(syms, P)], RH2_DATIVE)
    assert (worst["hydride_n_contacts"], worst["hydride_worst_where"]) == (2, "Rh0-H2"), worst
    syms, P = _rh2_frame(1.55)                                # both in the band: no anomaly
    assert HY.inspect_hydride(syms, P, RH2_DATIVE)["anoms"] == []


@pytest.mark.parametrize("smiles", ["N->[Pt+2](<-N)(Cl)Cl", "[H-].[Na+]", "c1ccncc1"])
def test_the_terminal_hydride_axis_changes_nothing_without_a_metal_hydride(smiles, monkeypatch):
    from delfin.weddell.detectors import find_hydride_donor as HY
    monkeypatch.setenv("WEDDELL2_TERMINAL_HYDRIDE", "0")
    off = HY.hydride_contacts_from_smiles(smiles)
    monkeypatch.delenv("WEDDELL2_TERMINAL_HYDRIDE", raising=False)
    assert HY.hydride_contacts_from_smiles(smiles) == off == []


# ----------------------------------------------------------------- WEDDELL charge messages

@pytest.mark.parametrize("smiles", [FE_DATIVE, FE_CHARGE_SEP, PT_DATIVE, RU_DATIVE, RH2_DATIVE,
                                    "[H+][Co-](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"])
def test_the_charge_balance_report_reads_a_hydride_as_written(smiles):
    # red before on an RDKit that drops the hydride's charge (and for the proton on every RDKit):
    # the sanitized sum came out one unit off and the report said unbalanced
    from delfin.weddell.detectors.charge_balance import charge_balance_report
    rep = charge_balance_report("", smiles)
    assert rep["sanitized_total_charge"] == rep["smiles_total_charge"], rep
    assert rep["ok"] is True, rep


@pytest.mark.parametrize("smiles, total", [(FE_DATIVE, 1), (PT_DATIVE, 0), (RU_DATIVE, -1), (RH2_DATIVE, 1),
                                           ("[H+][Co-](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]", 0)])
def test_the_energy_realism_charge_reads_a_hydride_as_written(smiles, total):
    from delfin.weddell.detectors.find_energy_realism import charge_balance_extended
    rep = charge_balance_extended(smiles)
    assert (rep["sum_formal_charge"], rep["sanitized_total_charge"]) == (total, total), rep


# ----------------------------------------------------------------- MANTA lone-pair MD (behind its switches)

@pytest.mark.parametrize("smiles, metal, ox", [(FE_DATIVE, "Fe", 2), (FE_BRACKET, "Fe", 2),
                                               (_CO_PROTON, "Co", 1), (_CO_BRACKET, "Co", 1)])
def test_the_lone_pair_seat_reads_the_oxidation_state_of_a_dative_hydride(smiles, metal, ox, monkeypatch):
    # behind DELFIN_FFFREE_LONE_PAIR_SPACE + _MD (default off): the seat step reads Fe(II) and
    # Co(I) in every spelling (the proton on Co loses its plus in the default parse on every RDKit)
    from delfin.manta import _lone_pair_space as LPS
    seen = []

    def _seat_frame(syms, pts, ox):
        seen.append(ox)
        return pts, 0, None

    monkeypatch.setenv(LPS.FLAG, "1")
    monkeypatch.setenv(LPS.LONE_PAIR_MD_FLAG, "1")
    monkeypatch.setattr(LPS, "seat_frame", _seat_frame)
    LPS.seat_results([("1\n\n%s 0.0 0.0 0.0\n" % metal, "frame")], smiles)
    assert seen == [ox], seen


@pytest.mark.parametrize("smiles, metal, ox", [(FE_DATIVE, "Fe", 2), (FE_BRACKET, "Fe", 2),
                                               (_CO_PROTON, "Co", 1), (_CO_BRACKET, "Co", 1)])
def test_the_converter_lone_pair_md_reads_the_oxidation_state_of_a_hydride_as_written(
        smiles, metal, ox, monkeypatch):
    # behind DELFIN_FFFREE_LONE_PAIR_MD_EARLY (default off): the FF-free builder records the
    # complex's oxidation state before it builds; Fe(II) and Co(I) in every spelling.  The
    # decomposition is stubbed to a geometry the builder declines, so only this step runs.
    from delfin.manta import _lone_pair_space as LPS
    from delfin.manta import converter_backend as CB
    seen = []
    monkeypatch.setenv(LPS.LONE_PAIR_MD_FLAG + "_EARLY", "1")
    monkeypatch.setattr(LPS, "set_current_os", seen.append)
    monkeypatch.setattr(CB.DEC, "decompose",
                        lambda smi: {"metal": metal, "cn": 5, "geometry": "no-such-geometry"})
    assert CB._fffree_isomers(smiles) is None
    assert seen == [ox], seen


# ----------------------------------------------------------------- mutants the tests must see

def _fold_dropping_the_charge(smi):
    """Mutant: the H goes into the metal's H count, its charge is lost (what the default parse did
    up to RDKit 2025.09.1).  Built explicitly, as the neutral-H spelling, so it is the loss on every RDKit."""
    return Chem.MolFromSmiles(smi.replace("[H-]->", "[H]").replace("<-[H-]", "[H]").replace("[H-]", "[H]"))


def _fold_dropping_the_h(smi):
    """Mutant: the charge goes to the metal, the H is lost."""
    mol = mol_keeping_hydride_charge(smi)
    if mol is None or "[H-]" not in smi:
        return mol
    rw = Chem.RWMol(mol)
    for a in rw.GetAtoms():
        if a.GetSymbol() in ("Fe", "Pt", "Ru", "Rh", "Ir"):
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(True)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


@pytest.mark.parametrize("mutant", [_fold_dropping_the_charge, _fold_dropping_the_h])
def test_a_broken_fold_turns_the_checks_red(mutant, monkeypatch, _no_crystal_data):
    from delfin.weddell.detectors import dcount_polyhedron as DCP
    monkeypatch.setattr(OXS, "mol_keeping_hydride_charge", mutant)
    monkeypatch.setattr(DCP, "mol_keeping_hydride_charge", mutant)
    with pytest.raises(AssertionError):
        test_the_dcount_parent_reads_the_hydride_as_h_minus(FE_DATIVE, 1, 2, 6)
    with pytest.raises(AssertionError):
        test_a_d8_hydride_built_tetrahedral_is_flagged_in_every_spelling(RH_DATIVE, None)
    with pytest.raises(AssertionError):
        test_a_scheme_species_with_a_dative_hydride_carries_its_own_charge()
