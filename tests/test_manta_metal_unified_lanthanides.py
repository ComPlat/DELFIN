"""Which elements DELFIN_FFFREE_METAL_UNIFIED moves, predicate by predicate (op10-6).

Seven MANTA modules (_h_vsepr_realism, _cp_piano_stool, _pi_h_projector, _fix_sp2n_planarize,
_fix_sp3_n_pyramidality, _fix_sp3_h_tetrahedrality, _coord_angle_corrector) answer "is this a
metal?" by looking the symbol up in _Z_BY_SYMBOL and the number up in _METAL_Z_RANGES. The
number range covers Ce..Lu and Ac..Lr, the symbol table jumps from La (57) to Hf (72) and has
no actinide, so with the switch off Ce..Lu and every actinide are not metals there. The switch
(default off, paper-1 code stays byte-identical) routes them and seven more predicates through
delfin/manta/_elements.py.

The switch is NOT a lanthanide/actinide fix alone. These tests pin, for every element 1..103,
the verdicts it changes, so a reader of the best-configuration question sees the whole reach:
besides Ln/An it moves Sb and Po in the seven modules, the s-block, Al, Ga, In, Tl, Ge, Sb and
Po in _bond_decollapse, Fr, Ra and Am..Lr in _system_classifier and topology_hard_gate, Sb, Te
and Am..Lr in hapto_declash, and Po in _rotamer_diversity and _topology_hash.
"""
import importlib

import pytest

from delfin.manta import _elements as EL

SEVEN = ("_h_vsepr_realism", "_cp_piano_stool", "_pi_h_projector", "_fix_sp2n_planarize",
         "_fix_sp3_n_pyramidality", "_fix_sp3_h_tetrahedrality", "_coord_angle_corrector")

LN = "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split()
AN_EARLY = "Ac Th Pa U Np Pu".split()
AN_LATE = "Am Cm Bk Cf Es Fm Md No Lr".split()

# predicate -> (argument kind, elements that become metals, elements that stop being metals)
_SEVEN_MOVE = ("sym", set(LN) | set(AN_EARLY) | {"Po"}, {"Sb"})
EXPECTED_MOVES = {
    **{("delfin.manta." + m, "_is_metal_sym"): _SEVEN_MOVE for m in SEVEN},
    ("delfin.manta._bond_decollapse", "_is_metal"): (
        "sym",
        set(LN[1:-1]) | set(AN_EARLY)
        | set("Li Be Na Mg Al K Ca Ga Rb Sr In Cs Ba Tl Po".split()),
        {"Ge", "Sb"}),
    ("delfin.manta._rotamer_diversity", "_is_metal"): ("z", {"Po"}, set()),
    ("delfin.manta._system_classifier", "_is_metal"): ("z", set(), set(AN_LATE) | {"Fr", "Ra"}),
    ("delfin.manta._topology_hash", "_is_metal_z"): ("z", {"Po"}, set()),
    ("delfin.manta._topology_hash", "_is_metal_sym"): ("sym", {"Po"}, set()),
    ("delfin.manta.hapto_declash", "_is_metal"): ("sym", set(), set(AN_LATE) | {"Sb", "Te"}),
    ("delfin.topology_hard_gate", "_is_metal"): (
        "sym", {"Po"}, set(AN_LATE) | {"Ge", "Sb", "Fr", "Ra"}),
}


def _verdicts(monkeypatch, modname, fname, kind, unified):
    if unified:
        monkeypatch.setenv("DELFIN_FFFREE_METAL_UNIFIED", "1")
    else:
        monkeypatch.delenv("DELFIN_FFFREE_METAL_UNIFIED", raising=False)
    fn = getattr(importlib.import_module(modname), fname)
    return {sym: bool(fn(z if kind == "z" else sym)) for z, sym in EL.SYMBOL_BY_Z.items()}


@pytest.mark.parametrize("modname", SEVEN)
def test_switch_off_keeps_the_legacy_hole_ce_to_lu_and_actinides(monkeypatch, modname):
    old = _verdicts(monkeypatch, "delfin.manta." + modname, "_is_metal_sym", "sym", False)
    assert old["La"] and old["Hf"] and old["Fe"]
    assert not any(old[s] for s in LN + AN_EARLY + AN_LATE)


@pytest.mark.parametrize("modname", SEVEN)
def test_switch_on_makes_lanthanides_and_early_actinides_metals(monkeypatch, modname):
    new = _verdicts(monkeypatch, "delfin.manta." + modname, "_is_metal_sym", "sym", True)
    assert all(new[s] for s in ["La"] + LN + AN_EARLY)


@pytest.mark.parametrize("key", sorted(EXPECTED_MOVES), ids=lambda k: f"{k[0].rsplit('.', 1)[1]}.{k[1]}")
def test_unified_path_moves_exactly_these_elements(monkeypatch, key):
    modname, fname = key
    kind, gained, lost = EXPECTED_MOVES[key]
    old = _verdicts(monkeypatch, modname, fname, kind, False)
    new = _verdicts(monkeypatch, modname, fname, kind, True)
    assert {s for s in old if new[s] and not old[s]} == gained
    assert {s for s in old if old[s] and not new[s]} == lost


def test_switch_on_every_predicate_agrees_with_the_one_source(monkeypatch):
    for (modname, fname), (kind, _g, _l) in EXPECTED_MOVES.items():
        new = _verdicts(monkeypatch, modname, fname, kind, True)
        assert new == {s: s in EL.METALS for s in new}, (modname, fname)
