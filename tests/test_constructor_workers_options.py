"""The best-input rule reaches the tool through build_frames, and the workers' own defaults
stay the old builds.

``build_frames`` applies ``input_for`` once for every entry point (dashboard button, CONTROL,
pipeline block): rxembed gets the dative form with ``geometries='all'`` and the SMILES as
written as its fallback, Molassembler ``shapes='all'``.  The workers themselves default to
``'default'`` -- the cluster batch passes no options and names its mode ``default``, so a
benchmark run builds what it always built.  The real builds are in
``tests/test_rxembed_molassembler_metallogen_are_constructors.py`` (they run where the tool's
environment is).
"""

import json
import stat

import pytest

pytest.importorskip("rdkit")

from delfin.common import external_builders as eb  # noqa: E402
from delfin.cluster_bench.tool_workers import smiles_tools as st  # noqa: E402

CISPLATIN = "[NH3+][Pt-2]([NH3+])(Cl)Cl"
CISPLATIN_DATIVE = "N->[Pt](<-N)(Cl)Cl"


def test_the_workers_default_to_the_old_build():
    assert st.RXEMBED_DEFAULTS["geometries"] == "default"
    assert st.MOLASSEMBLER_DEFAULTS["shapes"] == "default"


def test_geometry_choice_port():
    """The port of rx_v3_lib.geometry_choice: every polyhedron for the CN,
    None for what rxembed cannot bind one geometry to."""
    assert st.geometry_choice([]) == (None, "default:no_metal_read")
    geoms, note = st.geometry_choice(
        [{"metal": 0, "sym": "Pt", "q": 2, "sites": 4, "faces": 0,
          "geoms": ["4_square_planar", "4_tetrahedral"]}])
    assert geoms == ["4_square_planar", "4_tetrahedral"]
    assert note == "all_cn4"
    assert st.geometry_choice([{"sites": 4, "geoms": ["a"]}, {"sites": 4, "geoms": ["a"]}])[0] is None
    geoms, note = st.geometry_choice(
        [{"metal": 0, "sym": "Pt", "q": 2, "sites": 4, "faces": 0, "geoms": []}])
    assert geoms is None
    assert note == "default:no_register_for_4_sites"


def _fake_tool(tmp_path):
    """An interpreter stand-in that records the request build_frames hands the worker."""
    seen = tmp_path / "seen.json"
    script = tmp_path / "fake_python"
    # argv: -m delfin.common.external_builders TOOL REQUEST RESULT
    script.write_text("#!/bin/sh\ncp \"$4\" \"%s\"\n"
                      "printf '%%s' '{\"frames\": [{\"label\": \"x\", \"symbols\": [\"Pt\"], "
                      "\"coords\": [[0, 0, 0]], \"energy\": null}], \"error\": null}' > \"$5\"\n"
                      % seen)
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return str(script), seen


@pytest.mark.parametrize("smiles", [CISPLATIN, CISPLATIN_DATIVE])
def test_build_frames_hands_rxembed_the_dative_form_and_every_polyhedron(smiles, tmp_path):
    python, seen = _fake_tool(tmp_path)
    frames, error = eb.build_frames("rxembed", smiles, python=python, workdir=str(tmp_path))
    assert error is None and len(frames) == 1
    req = json.loads(seen.read_text())
    assert "->" in req["smiles"] and "[Pt+2]" in req["smiles"]
    assert req["options"]["geometries"] == "all"
    assert req["options"]["as_drawn"] == smiles


def test_build_frames_hands_molassembler_charge_separated_every_shape(tmp_path):
    python, seen = _fake_tool(tmp_path)
    eb.build_frames("molassembler", CISPLATIN_DATIVE, python=python, workdir=str(tmp_path),
                    timeout=600)
    req = json.loads(seen.read_text())
    assert "->" not in req["smiles"] and "[NH3+]" in req["smiles"]
    assert req["options"]["shapes"] == "all"
    assert req["options"]["wall_s"] == 540.0


def test_an_option_the_caller_passes_wins_over_the_rule(tmp_path):
    python, seen = _fake_tool(tmp_path)
    eb.build_frames("rxembed", CISPLATIN, options={"geometries": "default"}, python=python,
                    workdir=str(tmp_path))
    assert json.loads(seen.read_text())["options"]["geometries"] == "default"


def test_the_split_tools_get_the_smiles_as_written(tmp_path):
    python, seen = _fake_tool(tmp_path)
    eb.build_frames("mecobi", CISPLATIN, python=python, workdir=str(tmp_path))
    req = json.loads(seen.read_text())
    assert req["smiles"] == CISPLATIN and req["spec"]["metal"] == "Pt"
