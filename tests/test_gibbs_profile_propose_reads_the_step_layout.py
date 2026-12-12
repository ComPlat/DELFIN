"""``propose`` on the step layout ``final_Opt_<X>_educt`` / ``final_OptTS_<X>_TS``
/ ``final_Opt_<X>_product``, and ``check`` on outputs a route leaves out.

On a folder in this layout the proposal ordered the states educt, product,
an invented ``TS-1-uncomputed``, then TS1, gave each pathway one state, and
kept 4 states of a 9-output folder -- while ``check`` called the route sound.
Now the steps are one mechanism, chained in their order (the product of
one step leads to the educt of the next, see
``test_gibbs_profile_propose_chains_consecutive_steps.py``), a TS that has
an output is never replaced by a hump, and ``check`` names outputs no state
uses.

The outputs are written into ``tmp_path`` by the package's synthetic ORCA 6
writer: invented four-atom geometries and energies, no real calculation.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.cli import main as delfin_main
from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.orca_text import orca_output
from delfin.gibbs_profile.route import propose_route
from delfin.gibbs_profile.types import Kind

QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")

ATOMS = (("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63),
         ("H", -0.63, -0.63, 0.63), ("H", -0.63, 0.63, -0.63))

#: Invented G (Eh) per file; all different, so nothing reads as a duplicate.
G = {"TS1_educt": -40.500, "TS1_TS": -40.485, "TS1_product": -40.502,
     "TS2_educt": -40.503, "TS2_TS": -40.470, "TS2_product": -40.530}


def _write(folder: Path, stem: str, g: float) -> None:
    saddle = stem.endswith("_TS")
    prefix = "final_OptTS_" if saddle else "final_Opt_"
    shift = 0.001 * (sorted(G).index(stem) + 1 if stem in G else 9)
    atoms = tuple((e, x + shift, y, z) for e, x, y, z in ATOMS)
    text = orca_output(
        name=f"{prefix}{stem}.inp",
        command=("! wB97X-D4 def2-SVP OptTS Freq" if saddle
                 else "! wB97X-D4 def2-SVP Opt Freq"),
        atoms=atoms,
        frequencies=(0.0,) * 6 + ((-412.0,) if saddle else (1500.0,)),
        imaginary_index=6 if saddle else None,
        thermochemistry=[dict(temperature_k=298.15, e_el=g - 0.01, zpe=0.018,
                              enthalpy=g + 0.004, entropy_term=0.004,
                              gibbs=g, entropy_line=QRRHO)])
    (folder / f"{prefix}{stem}.out").write_text(text, encoding="utf-8")


@pytest.fixture()
def mechanism(tmp_path):
    folder = tmp_path / "Main mechanism"
    folder.mkdir()
    for stem, g in G.items():
        _write(folder, stem, g)
    return folder


def test_the_steps_are_one_mechanism_in_their_order(mechanism):
    route = propose_route(discover(mechanism))
    assert [s.name for s in route.states] == [
        "TS1-educt", "TS1", "TS1-product", "TS2-educt", "TS2", "TS2-product"]
    assert [(p.label, p.states) for p in route.pathways] == [
        ("mechanism", ("TS1-educt", "TS1", "TS1-product",
                       "TS2-educt", "TS2", "TS2-product"))]
    assert route.reference == "TS1-educt"


def test_no_hump_is_invented_where_a_ts_output_exists(mechanism):
    route = propose_route(discover(mechanism))
    ts_states = [s for s in route.states if s.kind is Kind.TS]
    assert [s.name for s in ts_states] == ["TS1", "TS2"]
    assert all(s.fragments for s in ts_states)
    assert not any("uncomputed" in s.name for s in route.states)


def test_every_output_of_the_folder_is_used(mechanism):
    route = propose_route(discover(mechanism))
    used = {key for s in route.states for key in s.fragments}
    assert len(used) == len(G)


def _gp(*args) -> int:
    return delfin_main(["gibbs-profile", *[str(a) for a in args]])


def test_check_calls_a_complete_route_sound(mechanism, tmp_path, capsys):
    route = tmp_path / "route.yaml"
    assert _gp("propose", mechanism, "-o", route) == 0
    capsys.readouterr()
    assert _gp("check", route) == 0
    assert "is sound" in capsys.readouterr().out


def test_check_names_outputs_no_state_uses(mechanism, tmp_path, capsys):
    route = tmp_path / "route.yaml"
    assert _gp("propose", mechanism, "-o", route) == 0
    _write(mechanism, "TS3_educt", -40.540)      # arrives after the proposal
    capsys.readouterr()
    assert _gp("check", route) == 0
    out = capsys.readouterr().out
    assert "is sound" not in out
    assert "not used" in out and "TS3_educt" in out
