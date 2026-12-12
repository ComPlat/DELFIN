"""``propose`` on the step layout chains the steps of one mechanism.

The group's folders ``final_Opt_<X>_educt`` / ``final_OptTS_<X>_TS`` /
``final_Opt_<X>_product`` hold the CONSECUTIVE steps of one mechanism
(the review's "Main mechanism" folder: TS1, TS2, TS3, each barrier read
from its own educt). The proposal made each step its own pathway, so two
steps stood in the same columns, educt over educt, as if they competed.
Now the steps are one pathway in their order; an educt that is the same
structure as the previous product is that intermediate, once; an educt that
is the same structure as an earlier EDUCT is a competing channel and
branches from it; an educt whose composition breaks the chain says so.

The outputs are written into ``tmp_path`` by the package's synthetic ORCA 6
writer: invented four-atom geometries and energies, no real calculation.
"""
from __future__ import annotations

from pathlib import Path

from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.orca_text import orca_output
from delfin.gibbs_profile.route import propose_route

QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")
CH4 = (("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63),
       ("H", -0.63, -0.63, 0.63), ("H", -0.63, 0.63, -0.63))
CH3O = CH4[:3] + (("O", -0.9, 0.9, -0.9),)


def _write(folder: Path, stem: str, g: float, shift: float,
           atoms=CH4) -> None:
    saddle = stem.endswith("_TS")
    prefix = "final_OptTS_" if saddle else "final_Opt_"
    moved = tuple((e, x + shift, y, z) for e, x, y, z in atoms)
    text = orca_output(
        name=f"{prefix}{stem}.inp",
        command=("! wB97X-D4 def2-SVP OptTS Freq" if saddle
                 else "! wB97X-D4 def2-SVP Opt Freq"),
        atoms=moved,
        frequencies=(0.0,) * 6 + ((-412.0,) if saddle else (1500.0,)),
        imaginary_index=6 if saddle else None,
        thermochemistry=[dict(temperature_k=298.15, e_el=g - 0.01, zpe=0.018,
                              enthalpy=g + 0.004, entropy_term=0.004,
                              gibbs=g, entropy_line=QRRHO)])
    (folder / f"{prefix}{stem}.out").write_text(text, encoding="utf-8")


def _folder(tmp_path, files) -> Path:
    root = tmp_path / "Main mechanism"
    root.mkdir()
    for stem, g, shift, *atoms in files:
        _write(root, stem, g, shift, *(atoms or [CH4]))
    return root


def test_the_intermediate_both_steps_share_appears_once(tmp_path):
    root = _folder(tmp_path, [
        ("TS1_educt", -40.500, 0.01), ("TS1_TS", -40.485, 0.02),
        ("TS1_product", -40.512, 0.03),
        ("TS2_educt", -40.512, 0.03),            # the same file again
        ("TS2_TS", -40.490, 0.05), ("TS2_product", -40.530, 0.06)])
    route = propose_route(discover(root))
    assert [(p.label, p.states) for p in route.pathways] == [
        ("mechanism", ("TS1-educt", "TS1", "TS1-product", "TS2",
                       "TS2-product"))]
    assert "TS2-educt" not in {s.name for s in route.states}


def test_steps_numbered_past_nine_keep_their_numeric_order(tmp_path):
    files = []
    for n in (1, 2, 10):
        base = -40.5 - 0.01 * n
        files += [(f"TS{n}_educt", base, 0.001 * n),
                  (f"TS{n}_TS", base + 0.015, 0.001 * n + 0.0004),
                  (f"TS{n}_product", base - 0.005, 0.001 * n + 0.0007)]
    route = propose_route(discover(_folder(tmp_path, files)))
    ts = [s for s in route.pathways[0].states if not s.endswith(("-educt",
                                                                 "-product"))]
    assert ts == ["TS1", "TS2", "TS10"]


def test_a_step_from_the_same_educt_is_a_competing_branch(tmp_path):
    root = _folder(tmp_path, [
        ("TS1a_educt", -40.500, 0.01), ("TS1a_TS", -40.485, 0.02),
        ("TS1a_product", -40.512, 0.03),
        ("TS1b_educt", -40.500, 0.01),           # the educt of TS1a again
        ("TS1b_TS", -40.480, 0.05), ("TS1b_product", -40.508, 0.06)])
    route = propose_route(discover(root))
    assert [(p.label, p.states) for p in route.pathways] == [
        ("mechanism", ("TS1a-educt", "TS1a", "TS1a-product")),
        ("TS1b", ("TS1a-educt", "TS1b", "TS1b-product"))]


def test_an_educt_of_another_composition_says_the_chain_breaks(tmp_path):
    root = _folder(tmp_path, [
        ("TS1_educt", -40.500, 0.01), ("TS1_TS", -40.485, 0.02),
        ("TS1_product", -40.512, 0.03),
        ("TS2_educt", -115.20, 0.04, CH3O), ("TS2_TS", -115.18, 0.05, CH3O),
        ("TS2_product", -115.22, 0.06, CH3O)])
    route = propose_route(discover(root))
    educt = next(s for s in route.states if s.name == "TS2-educt")
    assert educt.label.startswith("# CHECK: composition differs from "
                                  "TS1-product")
