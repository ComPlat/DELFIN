"""OCCUPIER_candidates=dcount, review of 29.12.2026 (user decisions C1, C2, C3; code K1, K2).

* C1 "Tor zuerst": the hard-donor gate decides before the plausibility
  window.  With an oxo, imido, nitrido or fluoride donor a high state of a
  gated metal is read above the window ([NiF6]2-, [PtF6]-, [AuF6]-, Fe(V)
  nitrido, ferrate(VI)), up to the highest state the metal is known to
  reach; without one it falls back with the hard-donor reason.
* C2 "auch bei Redox": the hidden ligand radicals of a closed-shell drawing,
  min(units, 3), are offered at the redox steps too ([Cr(bpy)3]2+ drawn as
  Cr(II): BS 3,2 at red1, BS 3,3 at red2; Scarborough et al. 2011).
* C3 "Einengen": ethers, thioethers, tertiary amines, hydroxypyranones and
  -pyridinones, salophen and dimethylglyoxime are no redox-active units.
* K1: the compiled patterns are built once into a tuple; K2: a log line is
  noted once per run, not once per process.
"""

from __future__ import annotations

import logging

import pytest

from delfin.occupier_dcount import dcount_candidates
import delfin.occupier_dcount_source as src
from delfin.occupier_dcount_source import (
    dcount_bundle, dcount_resolution, initial_ligand_radicals, parent_from_smiles,
)

BPY3 = "[{M}]123([n+]4ccccc4-c4cccc[n+]14)([n+]1ccccc1-c1cccc[n+]21)[n+]1ccccc1-c1cccc[n+]31"
FE_AQUA = ("[OH2+][Fe-4]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]", 2)
FE_BPY4 = ("c1cc[n+]2c(c1)-c1cccc[n+]1[Fe-8]2134([n+]2ccccc2-c2cccc[n+]21)([n+]1ccccc1-c1cccc[n+]13)"
           "[n+]1ccccc1-c1cccc[n+]14", 0)


def _charge(smiles):
    from rdkit import Chem
    return int(sum(a.GetFormalCharge() for a in Chem.MolFromSmiles(smiles).GetAtoms()))


def _read(smiles):
    return parent_from_smiles(smiles, _charge(smiles))


# ----------------------------------------------------------------- C1

@pytest.mark.parametrize("smiles, metal, os_", [
    ("F[Ni-2](F)(F)(F)(F)F", "Ni", 4),                       # [NiF6]2-
    ("F[Pt-](F)(F)(F)(F)F", "Pt", 5),                        # [PtF6]-
    ("F[Au-](F)(F)(F)(F)F", "Au", 5),                        # [AuF6]-
    ("F[Rh-](F)(F)(F)(F)F", "Rh", 5),                        # [RhF6]-
    ("N#[Fe-2](Cl)([NH3+])([NH3+])[NH3+]", "Fe", 5),         # Fe(V) nitrido
    ("O=[Fe](=O)([O-])[O-]", "Fe", 6),                       # ferrate(VI)
])
def test_a_hard_donor_opens_the_window_for_a_high_state(smiles, metal, os_):
    # red before: the window (Ni to III, Pt to IV, Au to III, Rh to IV, Fe to IV) came first
    info = _read(smiles)
    assert (info["status"], info["metal"], info["os"]) == ("ok", metal, os_)


@pytest.mark.parametrize("smiles, metal, os_", [
    ("O=[Ru](=O)([O-])[O-]", "Ru", 6),                       # ruthenate(VI), at the 4d threshold
    ("O=[Os](=O)([O-])[O-]", "Os", 6),
    ("F[Ir-](F)(F)(F)(F)F", "Ir", 5),                        # [IrF6]-, at the 5d threshold
    ("F[Co-2](F)(F)(F)(F)F", "Co", 4),                       # [CoF6]2-
    ("Cl[Mn-2](Cl)(Cl)(Cl)(Cl)Cl", "Mn", 4),                 # below the threshold, no hard donor
    ("Cl[Ru-2](Cl)(Cl)(Cl)(Cl)Cl", "Ru", 4),
])
def test_the_thresholds_and_the_states_below_them_stay_read(smiles, metal, os_):
    # pin (green before as well)
    info = _read(smiles)
    assert (info["status"], info["metal"], info["os"]) == ("ok", metal, os_)


@pytest.mark.parametrize("smiles", [
    "Cl[Ni-2](Cl)(Cl)(Cl)(Cl)Cl",                            # Ni(IV) without a hard donor
    "[Fe]123(Oc4ccccc4O1)(Oc4ccccc4O2)Oc1ccccc1O3",         # neutral Fe(cat)3 read as Fe(VI)
])
def test_without_a_hard_donor_the_gate_gives_its_reason_first(smiles):
    # red before: these fell back as "implausible", the window being checked first
    assert _read(smiles)["status"] == "high_os_without_hard_donor"


@pytest.mark.parametrize("smiles", ["Cl[Ru](Cl)(Cl)(Cl)(Cl)Cl", "Cl[Ir-](Cl)(Cl)(Cl)(Cl)Cl"])
def test_heavy_metals_at_their_threshold_without_a_hard_donor_fall_back(smiles):
    # pin: Ru(VI) and Ir(V) chlorides
    assert _read(smiles)["status"] == "high_os_without_hard_donor"


def test_a_hard_donor_does_not_open_the_window_past_the_highest_known_state():
    # pin: four radical O drawn on Fe read as Fe(VII); ferrate(VI) is as high as iron goes
    info = parent_from_smiles("[O][Fe]([O])([O])[O]", -1)
    assert info["status"] == "implausible"


# ----------------------------------------------------------------- C3

@pytest.mark.parametrize("smiles", [
    "CC1=C2[O][Cu-]([Cl])[O+]=C2C=CO1",                      # maltolate
    "CC1=C2[O][Cu-]([Cl])[O+]=C2C=CN1C",                     # deferiprone
    "OCC1=CC2=[O+][Cu-]([Cl])[O]C2=CO1",                     # kojate
    "C[O+]1c2ccccc2[O+](C)[Cu-2]1([Cl])[Cl]",                # veratrole
    "C[S+]1c2ccccc2[S+](C)[Cu-2]1([Cl])[Cl]",                # 1,2-bis(methylthio)benzene
    "C[N+]1(C)c2ccccc2[N+](C)(C)[Cu-2]1([Cl])[Cl]",          # N,N,N',N'-tetramethyl-o-phenylenediamine
    "C1=[N+]2c3ccccc3[N+]3=Cc4ccccc4[O][Ni-2]23[O]c2ccccc21",  # salophen
    "CC1=[N+](O)[Ni-4]2([N+](O)=C1C)[N+](O)=C(C)C(C)=[N+]2O",  # bis(dimethylglyoximato)
])
def test_innocent_lookalikes_are_no_redox_active_units(smiles):
    # red before: each was read as a dioxolene, dithiolene, phenylenediamide or diimine
    assert _read(smiles)["redox_ligands"] == []


@pytest.mark.parametrize("smiles", [
    "[Cl][Cu-]([Cl])[n+]1ccccc1",                            # pyridine
    "[Cl][Cu-]([Cl])[n+]1cc[nH]c1",                          # imidazole
    "CC1=[O+][Cu-]([Cl])[O]1",                               # acetate
    "O=C1[O][Cu][O]C1=O",                                    # oxalate
    "[Cl][Cu-]1[O]c2cccc3ccc[n+]1c23",                       # 8-quinolinolate
    "C1=[N+]2CC[N+]3=Cc4ccccc4[O][Ni-2]23[O]c2ccccc21",      # salen
    "[Cl][Cu-]1[n]2cccc2C=C2C=CC=[N+]21",                    # dipyrrin: no porphyrin
])
def test_common_innocent_ligands_stay_no_units(smiles):
    # pin (green before as well)
    assert _read(smiles)["redox_ligands"] == []


def test_a_biimidazole_is_a_diimine_not_a_corrole():
    # pin
    assert _read("[Cl][Cu-2]1([Cl])[n+]2cc[nH]c2-c2[nH]cc[n+]21")["redox_ligands"] == ["diimine"]


@pytest.mark.parametrize("smiles, expected", [
    ("[Cl][Fe-2]1([Cl])[O+]=c2ccccc2=[O+]1", ["dioxolene"]),                       # o-benzoquinone
    ("[Cl][Fe]1[O]c2ccccc2[N]1c1ccccc1", ["iminosemiquinone"]),                    # N-phenyl amidophenolate
    ("c1ccc2c(c1)[NH2+][Ni-2]1([NH2+]2)[NH2+]c2ccccc2[NH2+]1", ["phenylenediamide"] * 2),     # Ni(opda)2 2+
    ("c1ccc2c(c1)S[Ni-2]1(S2)Sc2ccccc2S1", ["dithiolene"] * 2),                          # [Ni(bdt)2]2-
    ("CC1=[N+](c2ccccc2)[Ni-2]([Cl])([Cl])[N+](c2ccccc2)=C1C", ["diimine"]),       # N-aryl DAB
])
def test_the_redox_active_members_of_the_narrowed_classes_stay(smiles, expected):
    # pin: the narrowing keeps the ligands the classes are for
    assert _read(smiles)["redox_ligands"] == expected


# ----------------------------------------------------------------- C2

def _list(smiles, charge, delta, mode=None):
    info = parent_from_smiles(smiles, charge)
    assert info["status"] == "ok", info
    config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": charge + delta}
    if mode is not None:
        config["OCCUPIER_initial_bs"] = mode
    seq, note = dcount_resolution(config, delta, None)
    assert seq is not None, note
    return info, {(e["m"], e["BS"]) for e in seq}, seq


def test_chromium_tris_bipyridine_dication_reaches_its_reduced_radical_states():
    # red before: the redox steps offered radicals only from the moved electrons
    smiles = BPY3.format(M="Cr-4")
    info, red1, _s = _list(smiles, 2, -1)
    assert info["d"] == 4 and (2, "3,2") in red1          # Cr(III) d3 with two bpy*-
    _info, red2, _s = _list(smiles, 2, -2)
    assert (1, "3,3") in red2                              # Cr(III) d3 with three bpy*-


def test_a_complex_without_units_keeps_its_redox_lists():
    # pin: no unit, no hidden radical at the redox steps
    smiles, charge = FE_AQUA
    for delta in (-1, 1, 2):
        info, _pairs, seq = _list(smiles, charge, delta)
        assert seq == dcount_candidates(d_parent=6, delta=delta, metal="Fe").sequence


def test_the_initial_bs_key_does_not_change_the_redox_steps():
    # pin of decision G: the key touches the parent only, also with the C2 radicals
    smiles = BPY3.format(M="Cr-4")
    lists = [_list(smiles, 2, -1, mode)[2] for mode in ("no", "yes", "auto")]
    assert lists[0] == lists[1] == lists[2]


@pytest.mark.parametrize("delta", [-3, -2, -1, 1, 2, 3])
@pytest.mark.parametrize("d", range(11))
def test_redox_step_hidden_radicals_pass_the_orca_convention_check(d, delta):
    # red before: no such parameter; every BS NA,NB starts from the plain m = NA + NB + 1
    from delfin.config import occupier_sequence_problems
    even = (d + delta) % 2 == 0
    seq = dcount_candidates(d_parent=d, delta=delta, metal="Fe", electrons_even=even,
                            redox_ligand_radicals=3).sequence
    if seq is None:
        return
    assert not occupier_sequence_problems({"even_seq" if even else "odd_seq": seq})
    plain = {e["m"]: e["index"] for e in seq if not e["BS"]}
    for e in seq:
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert e["m"] == na - nb + 1 and e["from"] == plain[na + nb + 1]


# ----------------------------------------------------------------- more than three units

def test_more_than_three_units_are_capped_at_three():
    # red before for the redox cap (no such function); the parent cap is pinned as well
    info = parent_from_smiles(*FE_BPY4)
    assert info["redox_ligands"] == ["diimine"] * 4
    n, note = initial_ligand_radicals({"OCCUPIER_candidates": "dcount"}, info)
    assert n == 3 and "4 redox-active ligand units" in note
    assert src.redox_ligand_radicals(info) == 3


# ----------------------------------------------------------------- K1, K2

def test_the_compiled_patterns_are_built_once_into_a_tuple():
    # red before: a module list filled in place
    first = src._redox_patterns()
    assert isinstance(first, tuple) and src._redox_patterns() is first


def test_a_fallback_line_is_logged_once_per_run_not_once_per_process(caplog):
    # red before: the second run with the same note stayed silent
    caplog.set_level(logging.WARNING, logger="delfin.occupier_dcount_source")
    for root in ("/runs/a", "/runs/b"):
        info = {"status": "implausible", "reason": "Fe(VII) d1 outside the window", "root": root}
        config = {"OCCUPIER_candidates": "dcount", "_occupier_dcount_parent": info, "charge": 0}
        dcount_bundle(config, 0, {})
    lines = [r for r in caplog.records if "fixed sequence" in r.getMessage()]
    assert len(lines) == 2


# ----------------------------------------------------------------- C5

FE_IBQ2_CL = ("Cl[Fe-4]12([O+]=C3C=CC=CC3=[N+]1c1ccccc1)[O+]=C1C=CC=CC1=[N+]2c1ccccc1", 0)
FE_CAT_CL2 = ("[Cl][Fe-]1([Cl])Oc2ccccc2O1", 0)                                  # Fe(III) catecholate
FE_PORPHINE = ("C1=CC2=[N+]3C1=Cc1ccc4[n]1[Fe-2]31[n]3c(ccc3=CC3=[N+]1C(=C4)C=C3)=C2", 0)
FE_CORROLE = ("C1=CC2=[N+]3C1=Cc1ccc4[n]1[Fe-]31[n]3c(ccc32)C=c2ccc([n]21)=C4", 0)


@pytest.mark.parametrize("case, expected", [
    (FE_IBQ2_CL, ["anion", "anion"]),                  # drawn at the quinone level: takes an electron
    (FE_CAT_CL2, ["cation"]),                          # drawn as catecholate: gives one
    (BPY3.format(M="Ru-4"), ["anion"] * 3),            # diimines: acceptors only
    (FE_PORPHINE, ["both"]),                           # porphyrin: both ways (compound I)
    (FE_CORROLE, ["cation"]),                          # corrole: donor (corrole*2-)
])
def test_each_unit_records_which_way_its_radical_goes(case, expected):
    # red before: no unit directions
    smiles, charge = case if isinstance(case, tuple) else (case, 2)
    assert parent_from_smiles(smiles, charge).get("redox_directions") == expected


def test_three_diimines_get_no_radical_cation_states_at_the_start():
    # [Ru(bpy)3]2+: d5, d4 and d3 with one, two and three bpy*- stay; the d7, d6, d8 and d5/d7/d9
    # branches that need a bpy radical cation go (m 9 and BS 5,3 with them): 10 candidates, not 12
    smiles = BPY3.format(M="Ru-4")
    _info, pairs, seq = _list(smiles, 2, 0)
    assert len(seq) == 10 and (9, "") not in pairs and (3, "5,3") not in pairs
    assert (7, "") in pairs and (1, "3,3") in pairs                       # d3 with three bpy*-
    _info, yes_pairs, yes_seq = _list(smiles, 2, 0, "yes")
    assert len(yes_seq) == 12 and (9, "") in yes_pairs                     # yes lifts the limit


def test_iron_bis_iminobenzoquinone_still_reaches_bs52():
    # pin of decision E with C5: the quinone-level drawing takes the two electrons
    info, pairs, _seq = _list(*FE_IBQ2_CL, 0)
    assert info["d"] == 7 and (4, "5,2") in pairs


@pytest.mark.parametrize("radicals, directions, expected", [
    (1, None, {-1, 1}), (2, None, {-2, 0, 2}), (3, None, {-3, -1, 1, 3}),
    (2, ["anion", "anion"], {2}), (2, ["cation", "anion"], {0}), (1, ["both"], {-1, 1}),
    (3, ["anion", "anion"], set()),                    # fewer units than radicals
])
def test_the_net_transfers_follow_the_unit_directions(radicals, directions, expected):
    # red before: no such function
    from delfin import occupier_dcount
    assert occupier_dcount.hidden_radical_transfers(radicals, directions) == expected
