"""run_rxembed / run_molassembler accept the benchmark's options: geometries
('all' = every polyhedron of rxembed's register for the site count; 'default' =
rxembed's own polyhedron) and shapes ('all' = every shape combination per
metal centre; 'default' = Molassembler's own pick).  The real builds run only
where the tool is: the interpreter DELFIN_<TOOL>_PYTHON names, or the
environment ``python -m delfin.installer`` builds.  Without it the tests skip.
"""

import pytest

pytest.importorskip("rdkit")

from delfin.common.constructor_inputs import input_for
from delfin.cluster_bench.tool_workers import smiles_tools as st

CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"
ZNCL4 = "Cl[Zn-2](Cl)(Cl)Cl"


def test_input_for_rxembed_dative_form():
    """The default rule: rxembed gets the dative form, same molecule."""
    out = input_for("rxembed", CISPLATIN)
    assert out["form"] == "dative"
    assert "->" in out["smiles"]


def test_geometry_choice_port():
    """The port of rx_v3_lib.geometry_choice: every polyhedron for the CN,
    None for what rxembed cannot bind one geometry to."""
    assert st.geometry_choice([]) == (None, "default:no_metal_read")
    geoms, note = st.geometry_choice(
        [{"metal": 0, "sym": "Pt", "q": 2, "sites": 4, "faces": 0,
          "geoms": ["4_square_planar", "4_tetrahedral"]}])
    assert geoms == ["4_square_planar", "4_tetrahedral"]
    assert note == "all_cn4"
    geoms, note = st.geometry_choice(
        [{"metal": 0, "sym": "Pt", "q": 2, "sites": 4, "faces": 0, "geoms": []}])
    assert geoms is None
    assert note == "default:no_register_for_4_sites"


def test_rxembed_worker_skips_without_env():
    """The worker builds every listed polyhedron when rxembed is importable;
    the test skips where it is not."""
    pytest.importorskip("rxembed")

    import tempfile
    work = tempfile.mkdtemp()
    frames, extra = st.run_rxembed(CISPLATIN, work, {"geometries": "all"})
    assert frames, "rxembed returned no frames"
    frames_default, _ = st.run_rxembed(CISPLATIN, work, {"geometries": "default"})
    assert frames_default


def test_molassembler_worker_skips_without_env():
    """The worker builds every shape combination when Molassembler is there;
    'default' stays reachable, reproducing the old runs."""
    pytest.importorskip("scine_molassembler")

    import tempfile
    work = tempfile.mkdtemp()
    frames_all, extra = st.run_molassembler(ZNCL4, work, {"shapes": "all"})
    assert frames_all
    frames_default, _ = st.run_molassembler(ZNCL4, work, {"shapes": "default"})
    assert frames_default
    assert extra["n_components"] >= 1
