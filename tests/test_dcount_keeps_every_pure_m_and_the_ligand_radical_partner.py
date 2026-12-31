"""OCCUPIER_candidates=dcount at a redox step, round 10 (independent review 30.12.2026, user decisions 30.12.2026).

"Reine m immer + Radikal-BS": at every oxidation and reduction dcount keeps

* every pure m of the d-count list (a spin change of five in m lies outside
  any window: Fe(II) low spin m 1 to Fe(III) high spin m 6, Fe(III) or Mn(II)
  high spin m 6 to low spin m 1, Co(III) low spin to Co(II) high spin);
* the one-ligand-radical broken symmetry of every metal state
  ('ligand-radical-bs': Fe(III)-phenoxyl BS 5,1, Cu(II)-phenoxyl BS 1,1, the
  compound-I-type BS 2,1, Co(II) low spin with a radical anion BS 3,1), at a
  reduction always and at an oxidation only after an open-shell winner (m > 1
  or broken symmetry): a closed-shell metal with one ligand radical is a plain
  doublet (refinement, user decision 30.12.2026);
* every other broken symmetry only where the auto rules name it, matched on
  its NA,NB label (review I1: the rules carry BS 2,2, 3,3, 4,3 at another m);
* and OCCUPIER.txt names what was left out.

The rules' top m is the d-count list's own, not the CONTROL ladder's (N6);
the note tells a missing winner from a missing baseline and from an error
(N5); a kept broken symmetry always starts from a kept earlier pure state (N9).
"""

from __future__ import annotations

import pytest

from delfin.config import _load_template_defaults
from delfin.occupier_auto import record_auto_preference
from delfin.occupier_dcount import dcount_candidates
from delfin.occupier_dcount_source import dcount_resolution, redox_ligand_radicals


def _info(metal, os_, d, units=(), dirs=None):
    return {"status": "ok", "metal": metal, "os": os_, "d": d, "source": "SMILES", "n_metals": 1,
            "redox_ligands": list(units), "redox_directions": list(dirs) if dirs else None,
            "charge": 0, "smiles": ""}


@pytest.fixture
def run_root(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _won(delta, m, bs="", index=1):
    record_auto_preference("even" if m % 2 == 1 else "odd", index, delta, m_value=m, bs_value=bs)


def _resolve(info, delta, winners, submode="dcount", **extra):
    for dl, (m, bs) in winners.items():
        _won(dl, m, bs)
    cfg = {**_load_template_defaults(), "OCCUPIER_candidates": submode, "_occupier_dcount_parent": info,
           "charge": delta, **extra}
    seq, note = dcount_resolution(cfg, delta, None)
    return {(e["m"], e["BS"]) for e in seq}, note, seq


def _origins(info, delta):
    res = dcount_candidates(d_parent=info["d"], delta=delta, metal=info["metal"],
                            redox_ligand_radicals=redox_ligand_radicals(info),
                            ligand_unit_directions=info.get("redox_directions"))
    return {(e["m"], e["BS"]): o for e, o in zip(res.sequence, res.origins)}


# ----------------------------------------------------- I3 (a): every pure m

@pytest.mark.parametrize("label, info, delta, winners, wanted", [
    ("Fe(II) low spin m 1 -> Fe(III) high spin m 6", _info("Fe", 2, 6), +1, {0: (1, "")}, 6),
    ("Mn(I) low spin m 1 -> Mn(II) high spin m 6", _info("Mn", 1, 6), +1, {0: (1, "")}, 6),
    ("Fe(III) high spin m 6 -> Fe(II) low spin m 1", _info("Fe", 3, 5), -1, {0: (6, "")}, 1),
    ("Mn(II) high spin m 6 -> Mn(I) low spin m 1", _info("Mn", 2, 5), -1, {0: (6, "")}, 1),
])
def test_a_spin_change_of_five_in_m_is_kept(run_root, label, info, delta, winners, wanted):
    # red before (fa52d4998): m 6 / m 1 lay outside the window of the preceding winner and were dropped
    kept, note, _ = _resolve(info, delta, winners)
    assert (wanted, "") in kept, (label, kept)
    full, _, _ = _resolve(info, delta, {}, "dcount_all")
    assert {p for p in full if not p[1]} <= kept


def test_co3_low_spin_to_co2_high_spin_whatever_the_window(run_root):
    # red before: with OWN_TREE_PURE_WINDOW=1 only m 2 ran after a Co(III) low-spin m 1 winner
    kept, _, _ = _resolve(_info("Co", 3, 6), -1, {0: (1, "")}, OWN_TREE_PURE_WINDOW=1)
    assert {(2, ""), (4, "")} <= kept


# ------------------------------------------- I3 (b): the ligand-radical partner

@pytest.mark.parametrize("label, info, delta, winners, wanted", [
    ("Fe(III) high spin m 6 ox1: Fe(III)-phenoxyl", _info("Fe", 3, 5), +1, {0: (6, "")}, (5, "5,1")),
    ("Cu(II) m 2 ox1: Cu(II)-phenoxyl open-shell singlet", _info("Cu", 2, 9), +1, {0: (2, "")}, (1, "1,1")),
    ("Fe(III) ox2 after an Fe(IV) S = 1 winner: compound-I type",
     _info("Fe", 3, 5), +2, {0: (2, ""), 1: (3, "")}, (2, "2,1")),
    ("Co(II) low spin m 2 red1: Co(II) high spin with a radical anion", _info("Co", 2, 7), -1, {0: (2, "")},
     (3, "3,1")),
])
def test_the_ligand_radical_bs_partner_is_kept(run_root, label, info, delta, winners, wanted):
    # red before: an oxidation got no BS without OWN_BS_IN_OXIDATION, and a reduction only the
    # BS(m-1,1) of the preceding winner; no recognised redox-active unit rescues these
    kept, _, _ = _resolve(info, delta, winners)
    assert wanted in kept, (label, kept)
    assert any(o.startswith("ligand-radical-bs:") for o in _origins(info, delta)[wanted])


def test_an_oxidation_after_a_closed_shell_winner_adds_no_ligand_radical_bs(run_root):
    # pin (the refinement, user decision 30.12.2026; also absent before): Ni(II) low spin m 1
    # oxidised -- a diamagnetic metal with one ligand radical is a plain doublet, BS needs two
    # spin centres; the pure states all run
    info = _info("Ni", 2, 8)
    kept, note, _ = _resolve(info, +1, {0: (1, "")})
    origins = _origins(info, +1)
    radical = {p for p, o in origins.items() if any(x.startswith("ligand-radical-bs:") for x in o)}
    assert radical and not (radical & kept), (radical, kept)
    assert {p for p in origins if not p[1]} <= kept
    for bs in sorted(radical):
        assert f"BS {bs[1]}" in note


def test_a_reduction_after_a_closed_shell_winner_keeps_the_ligand_radical_bs(run_root):
    # red before: Co(III) low spin m 1 reduced kept no BS at all (BS(0,1) does not exist)
    kept, _, _ = _resolve(_info("Co", 3, 6), -1, {0: (1, "")})
    assert {(2, "2,1"), (4, "4,1")} <= kept


# ------------------------------------------------ I3 (c), (d): the rest, named

def test_other_bs_stay_with_the_rules_and_occupier_txt_names_what_was_left_out(run_root, monkeypatch):
    # red before for the note (it named no candidate); the two-radical BS stays left out (pin)
    kept, note, _ = _resolve(_info("Fe", 2, 6), -2, {0: (1, ""), -1: (2, "")})
    assert (1, "2,2") not in kept and (3, "4,2") not in kept
    assert note.endswith("left out (dcount_all would add): BS 2,2, BS 4,2")
    other = run_root / "other_run"
    other.mkdir()
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(other))
    _, nothing, _ = _resolve(_info("Fe", 3, 5), +1, {0: (6, "")})
    assert nothing.endswith("left out (dcount_all would add): nothing")


# ---------------------------------------------------------- I1: on the label

@pytest.mark.parametrize("info, delta, winners, wanted", [
    (_info("Ni", 2, 8), -2, {0: (3, ""), -1: (2, "2,1")}, {(1, "2,2")}),
    (_info("Cr", 3, 3), -3, {0: (4, ""), -1: (3, "3,1"), -2: (2, "3,2")}, {(1, "3,3"), (1, "2,2")}),
])
def test_a_bs_the_rules_name_is_kept_although_they_carry_it_at_another_m(run_root, info, delta, winners, wanted):
    # red before: the rules give (3, "2,2") and (3, "3,3"), the d-count list (1, "2,2") and
    # (1, "3,3"); the pair match dropped them.  No redox-active unit, so no hidden origin saves them
    kept, _, _ = _resolve(info, delta, winners)
    assert wanted <= kept, kept


# ---------------------------------------------------------- N6: the top m

def _small_ladder():
    return [{"deltas": [-3, -2, -1, 0, 1, 2, 3],
             "even_seq": [{"index": 1, "m": 1, "BS": "", "from": 0}],
             "odd_seq": [{"index": 1, "m": 2, "BS": "", "from": 0}]}]


def test_the_neighbourhood_does_not_depend_on_the_control_ladders_top_m(run_root):
    # red before: a ladder with top m 1 blocked BS(M,N+1), so BS 4,2 after a BS 4,1 winner was dropped
    info = _info("Fe", 2, 6)
    template, _, _ = _resolve(info, -2, {0: (5, ""), -1: (4, "4,1")})
    small, _, _ = _resolve(info, -2, {}, _occupier_sequence_blocks=_small_ladder())
    assert (3, "4,2") in template
    assert small == template


# ----------------------------------------------------------- N5: three notes

def test_the_note_tells_a_missing_winner_a_missing_baseline_and_an_error_apart(run_root, monkeypatch):
    # red before: all three said "no winner of the preceding step recorded"
    import delfin.occupier_auto as auto
    import delfin.occupier_sequences as sequences
    info = _info("Fe", 3, 5)
    full, _, _ = _resolve(info, -1, {}, "dcount_all")
    kept, note, _ = _resolve(info, -1, {})
    assert kept == full and note.endswith("no winner of the preceding step recorded, so the full list")
    _won(0, 6)
    monkeypatch.setattr(sequences, "_get_custom_baseline_sequences", lambda config: None)
    kept, note, _ = _resolve(info, -1, {})
    assert kept == full and note.endswith("no baseline ladder for the winner rules, so the full list")
    monkeypatch.undo()
    monkeypatch.chdir(run_root)
    monkeypatch.setenv("DELFIN_OCC_ROOT", str(run_root))

    def _broken(*args, **kwargs):
        raise RuntimeError("damaged state")

    monkeypatch.setattr(auto, "winner_rule_neighbourhood", _broken)
    kept, note, _ = _resolve(info, -1, {})
    assert kept == full
    assert note.endswith("the preceding winner could not be read (RuntimeError), so the full list")


# ------------------------------------------------------ "from" integrity, N9

def _winners(parity_m):
    pure = [(m, "") for m in range(1, 9) if m % 2 != parity_m]
    bs = [(a - b + 1, f"{a},{b}") for a in range(1, 6) for b in range(1, a + 1) if (a - b + 1) % 2 != parity_m]
    return pure + bs


@pytest.mark.parametrize("window", [1, 3])
def test_every_from_points_at_an_earlier_kept_candidate_and_bs_at_its_high_spin_partner(
        tmp_path, monkeypatch, window):
    # red before for the partner (46 kept BS started from 0 at window 3, 170 at window 1, review N9);
    # the rest is a pin: no "from" at a dropped candidate, at itself or at a later one
    monkeypatch.chdir(tmp_path)
    cases = 0
    for d in range(0, 11):
        for units in ((), ("x",), ("x", "x", "x")):
            for delta in (-3, -2, -1, 1, 2, 3):
                info = _info("Fe", 2, d, units)
                cfg0 = {**_load_template_defaults(), "_occupier_dcount_parent": info, "charge": delta,
                        "OWN_TREE_PURE_WINDOW": window, "OCCUPIER_candidates": "dcount"}
                full, _ = dcount_resolution({**cfg0, "OCCUPIER_candidates": "dcount_all"}, delta, None)
                if full is None:
                    continue
                for m, bs in _winners(full[0]["m"] % 2):
                    root = tmp_path / f"{window}_{d}_{len(units)}_{delta}_{m}_{bs}"
                    root.mkdir()
                    monkeypatch.setenv("DELFIN_OCC_ROOT", str(root))
                    _won(delta - (1 if delta > 0 else -1), m, bs)
                    seq, note = dcount_resolution(cfg0, delta, None)
                    assert "so the full list" not in note, note
                    cases += 1
                    position = {e["index"]: i for i, e in enumerate(seq)}
                    plain = {e["m"]: e["index"] for e in seq if not e["BS"]}
                    for i, e in enumerate(seq):
                        assert e["from"] == 0 or (e["from"] in position and position[e["from"]] < i), e
                        if e["BS"]:
                            na, nb = (int(x) for x in e["BS"].split(","))
                            assert e["from"] == plain[na + nb + 1], (d, units, delta, (m, bs), e)
                    assert [e["index"] for e in seq] == [e["index"] for e in full if e["index"] in position]
    assert cases > 1000
